use crate::agg;
use agg::*;
use crate::build;
use rayon::prelude::*;
use std::collections::{BTreeSet, HashMap};
use std::fs::File;
use std::io::Write;
use std::path::Path;
use std::{collections::HashSet, path::PathBuf};
use std::error::Error;
use csv::Writer;
use ndarray::{Array2, Axis, s};
use statrs::distribution::{Binomial, DiscreteCDF, Poisson};
use adjustp::{adjust, Procedure};
use bio::io::fasta::{Reader, Record};
use crate::denoise_indel::{normalize_left, Allele};
use crate::linkage::{self, LinkCall};
use rust_htslib::bam::{Read as HtsRead, Reader as BamReader, Record as BamRecord};
use rust_htslib::bam::ext::BamRecordExtensions;

#[derive(Debug, Clone)]
pub struct Variant {
    pub pos: usize,
    pub ref_allele: String,
    pub alt_allele: String,
    pub variant_type: String,
    pub allele_count: usize,
    pub filter: Option<String>,
}

pub fn get_variants_from_cigar(
    cigar: &str,
    ref_seq: &str,
    alt_seq: &str,
    ref_start: usize,
    allelecount: usize,
) -> (Vec<Variant>, HashMap<usize, usize>) {
    let mut poscount = HashMap::new();
    let mut variants = Vec::new();
    let mut ref_pos = 0;
    let mut alt_pos = 0;

    let mut operations: Vec<(usize, char)> = Vec::new();
    let mut num = String::new();

    for c in cigar.trim_matches('"').chars() {
        // trim_matches removes quotes at start and end
        if c.is_digit(10) {
            num.push(c);
        } else {
            let number = num.parse::<usize>().expect("number {}");
            operations.push((number, c));
            num.clear();
        }
    }

    for (length, op) in operations {
        match op {
            '=' => {
                for i in 0..length {
                    let pos = ref_start + ref_pos + i;
                    *poscount.entry(pos).or_insert(0) += allelecount;
                }
                ref_pos += length;
                alt_pos += length;
            }
            'X' => {
                for i in 0..length {
                    let pos = ref_start + ref_pos + i;
                    *poscount.entry(pos).or_insert(0) += allelecount;
                    let ref_allele = &ref_seq[ref_pos + i..ref_pos + i + 1];
                    let alt_allele = &alt_seq[alt_pos + i..alt_pos + i + 1];
                    variants.push(Variant {
                        pos,
                        ref_allele: ref_allele.to_string(),
                        alt_allele: alt_allele.to_string(),
                        variant_type: "SNP".to_string(),
                        allele_count: allelecount,
                        filter:None,
                    });
                }
                ref_pos += length;
                alt_pos += length;
            }
            'I' => {
                let pos = ref_start + ref_pos;
                // *poscount.entry(pos).or_insert(0) += allelecount;
                let ref_allele = if ref_pos > 0 {
                    match ref_seq.get(ref_pos - 1..ref_pos) {
                        Some(allele) => allele,
                        None => {
                            println!("{} {} {}", ref_seq, ref_seq.len(), ref_pos);
                            "-"
                        }
                    }
                } else {
                    "-"
                };

                let alt_allele = match alt_seq.get(alt_pos - 1..alt_pos + length) {
                    Some(allele) => allele,
                    None => {
                        println!("{} {} {}", alt_seq, alt_seq.len(), alt_pos);
                        "-"
                    }
                };
                variants.push(Variant {
                    pos,
                    ref_allele: ref_allele.to_string(),
                    alt_allele: alt_allele.to_string(),
                    variant_type: "INS".to_string(),
                    allele_count: allelecount,
                    filter: None,
                });
                alt_pos += length;
            }

            'D' => {
                for i in 0..length {
                    let pos = ref_start + ref_pos + i;
                    *poscount.entry(pos).or_insert(0) += allelecount;
                }
                let pos = ref_start + ref_pos;
                let ref_allele = match ref_seq.get(ref_pos - 1..ref_pos + length) {
                    Some(allele) => allele,
                    None => {
                        println!("{} {} {}", ref_seq, ref_seq.len(), ref_pos);
                        "-"
                    }
                };

                let alt_allele = if alt_pos > 0 {
                    match alt_seq.get(alt_pos - 1..alt_pos) {
                        Some(allele) => allele,
                        None => {
                            println!("{} {} {}", alt_seq, alt_seq.len(), alt_pos);
                            "-"
                        }
                    }
                } else {
                    "-"
                };

                if ref_pos > 0 && alt_pos > 0 {
                    if let (Some(r), Some(a)) = (
                        ref_seq.get(ref_pos - 1..ref_pos),
                        alt_seq.get(alt_pos - 1..alt_pos),
                    ) {
                        if r != a {
                            println!("{} {} {}", r, a, cigar);
                        }
                    }
                }

                variants.push(Variant {
                    pos,
                    ref_allele: ref_allele.to_string(),
                    alt_allele: alt_allele.to_string(),
                    variant_type: "DEL".to_string(),
                    allele_count: allelecount,
                    filter: None,
                });
                ref_pos += length;
            }
            _ => (), //others skip
        }
    }
    (variants, poscount)
}
fn circuliarize_variants(variants: Vec<Variant>, ref_length: usize) -> Vec<Variant> {
    let mut circular_variants = Vec::new();
    for variant in variants {
        if variant.pos < ref_length {
            circular_variants.push(variant);
        }else{
            circular_variants.push(Variant {
                pos: variant.pos - ref_length,
                ref_allele: variant.ref_allele,
                alt_allele: variant.alt_allele,
                variant_type: variant.variant_type,
                allele_count: variant.allele_count,
                filter: variant.filter,
            });
        }
    }
    circular_variants
}

fn edge_reads(graph: &GraphicalGenome, edge: &str) -> HashSet<String> {
    graph
        .edges
        .get(edge)
        .and_then(|e| e.get("reads"))
        .map(|reads| {
            reads
                .as_array()
                .unwrap_or(&Vec::new())
                .iter()
                .filter_map(|r| r.as_str().map(String::from))
                .collect()
        })
        .unwrap_or_default()
}

fn get_graph_intervals(graph:&GraphicalGenome, length: i64) -> HashMap<&String, (i64, i64)>{
    let mut graph_intervals_dict = HashMap::new();
    for edge in graph.edges.keys() {
        // Edges without a variant record were never genotyped; a read crossing a bubble only via one does not cover it.
        let has_variant = graph.edges[edge]
            .get("variants")
            .and_then(|v| v.as_str())
            .map_or(false, |s| !s.is_empty());
        if !has_variant {
            continue;
        }
        let src = graph.edges[edge].get("src").unwrap().as_array().unwrap()[0].as_str().unwrap();
        let dst = graph.edges[edge].get("dst").unwrap().as_array().unwrap()[0].as_str().unwrap();
        // SOURCE/SINK have no anchor coordinate, and get_variant skips those edges outright.
        let anchor_pos = |name: &str| {
            graph
                .anchor
                .get(name)
                .and_then(|v| v.get("pos"))
                .and_then(|v| v.as_i64())
        };
        let (Some(startpos), Some(endpos)) = (anchor_pos(src), anchor_pos(dst)) else {
            continue;
        };
        // The graph is circular: the final anchor links straight back to the first.
        let end_unwrapped = if endpos > startpos {
            endpos
        } else if endpos < startpos {
            endpos + length
        } else {
            // Degenerate self-loop on one anchor: zero-width, nothing to cover.
            continue;
        };
        graph_intervals_dict.insert(edge, (startpos, end_unwrapped));
    }
    graph_intervals_dict
}


// /// All reads traversing any parallel edge between the same anchor pair (ref + alt paths).
fn bubble_cover_reads(graph_intervals_dict: &HashMap<&String, (i64, i64)>, pos: usize, graph: &GraphicalGenome) -> HashSet<String> {
    // let empty = Vec::new();
    let mut cover = HashSet::new();
    for (edge, (start, end)) in graph_intervals_dict.iter() {
        if pos >= *start as usize && pos < *end as usize {
            cover.extend(edge_reads(graph, edge));
        }
    }
    cover
}

/// Populates `read_record`/`cover_record` for one edge's variants: the raw position in `variants` finds the
/// bubble, the matching `variants_circular` entry names the record.
/// `graph_intervals_dict` holds raw (unwrapped) anchor coordinates: the closing bubble that crosses
/// the origin is stored as `[src.pos, dst.pos + ref_length)` so it stays ordered and half-open.
fn record_variant_reads(
    variants: &[Variant],
    variants_circular: &[Variant],
    graph_intervals_dict: &HashMap<&String, (i64, i64)>,
    graph: &GraphicalGenome,
    readlist: &[serde_json::Value],
    read_record: &mut HashMap<String, Vec<serde_json::Value>>,
    cover_record: &mut HashMap<String, HashSet<String>>,
) {
    for (raw_v, v) in variants.iter().zip(variants_circular.iter()) {
        let key = generate_variant_name(&v.clone());
        let cover_reads = bubble_cover_reads(&graph_intervals_dict, raw_v.pos, graph);
        read_record
            .entry(key.clone())
            .or_insert_with(Vec::new)
            .extend(readlist.to_vec());
        cover_record.entry(key).or_insert_with(HashSet::new).extend(cover_reads);
    }
}

/// `left_align`: the reference to left-align indels against; `None` keeps the spelling of the graph.
pub fn get_variant(
    graph: &mut GraphicalGenome,
    k: usize,
    ref_name: &str,
    ref_length: usize,
    left_align: Option<&[u8]>,
) -> (
    Vec<Variant>,
    HashMap<usize, usize>,
    HashMap<String, Vec<serde_json::Value>>,
    HashMap<String, HashSet<String>>,
) {
    let mut coverage = HashMap::new();
    let mut read_record = HashMap::new();
    let mut cover_record: HashMap<String, HashSet<String>> = HashMap::new();
    let mut var = Vec::new();
    let mut edgelist: Vec<_> = graph.edges.keys().collect();
    let graph_intervals_dict = get_graph_intervals(graph, ref_length as i64);
    edgelist.sort();
    for edge in edgelist {
        let cigar = graph
            .edges
            .get(edge)
            .and_then(|e| e.get("variants"))
            .cloned()
            .unwrap_or_else(|| serde_json::Value::String("".to_string()));

        if cigar.as_str().unwrap_or("").is_empty() {
            continue;
        }

        let src = graph
            .incoming
            .get(edge)
            .and_then(|edges| edges.first())
            .expect("Edge should have source node");
        let dst = graph
            .outgoing
            .get(edge)
            .and_then(|edge| edge.first())
            .expect("Edge should have dst");
        if src == "SOURCE" || dst == "SINK" {
            continue;
        }
        let refstart = graph.anchor[src]["pos"]
            .as_i64()
            .expect("Position should be a integer");

        let ref_seq = build::find_ref_edge(&graph, src, dst, ref_name, k);
        let src_seq = graph
            .anchor
            .get(src)
            .and_then(|anchor| anchor.get("seq").and_then(|seq| seq.as_str()))
            .unwrap_or("");
        let alt_sequence = src_seq.to_string()
            + &graph
                .edges
                .get(edge)
                .expect("edge not found")
                .get("seq")
                .and_then(|v| v.as_str())
                .unwrap_or("");
        // Keep the reference path for sequence reconstruction, but count only sample reads.
        let readlist: Vec<_> = graph.edges[edge]["reads"].as_array().into_iter().flatten()
            .filter(|read| read.as_str() != Some(ref_name))
            .cloned()
            .collect();
        let (variants, poscounts) = get_variants_from_cigar(
            &cigar.to_string(),
            &ref_seq,
            &alt_sequence,
            refstart as usize,
            readlist.len(),
        );
        // Align BEFORE `var` is extended and before the read records are keyed.
        let variants_circular = circuliarize_variants(variants.clone(), ref_length);
        let variants_circular = match left_align {
            Some(refseq) => variants_circular.iter().map(|v| left_align_variant(v, refseq)).collect(),
            None => variants_circular,
        };
        var.extend(variants_circular.clone());

        for (pos, count) in poscounts.iter() {
            if pos < &ref_length {
                *coverage.entry(*pos).or_insert(0) += count;
            }else{
                *coverage.entry(*pos - &ref_length).or_insert(0) += count;
            }
        }
        record_variant_reads(
            &variants,
            &variants_circular,
            &graph_intervals_dict,
            graph,
            &readlist,
            &mut read_record,
            &mut cover_record,
        );
    }
    // Bubble coverage also includes parallel edges traversed by the reference.
    for reads in cover_record.values_mut() {
        reads.remove(ref_name);
    }
    (var, coverage, read_record, cover_record)
}

/// Shift an indel maximally leftward so equivalent alignments get one canonical representation.
fn left_align_variant(variant: &Variant, refseq: &[u8]) -> Variant {
    // `normalize_left` indexes an indel by its anchor: the last reference base BEFORE the event.
    if variant.pos == 0
        || variant.ref_allele.is_empty()
        || variant.alt_allele.is_empty()
        || variant.ref_allele == "-"
        || variant.alt_allele == "-"
    {
        return variant.clone();
    }

    let allele = match variant.variant_type.as_str() {
        // ALT is the anchor base followed by the inserted sequence.
        "INS" => Allele::Ins(variant.alt_allele.as_bytes()[1..].to_vec()),
        // REF is the anchor base followed by the deleted sequence.
        "DEL" => Allele::Del((variant.ref_allele.len() - 1) as u32),
        _ => return variant.clone(),
    };

    let (anchor, normalized) = normalize_left(refseq, (variant.pos - 1) as u32, &allele);
    let anchor = anchor as usize;

    // Rebuild both alleles from the reference at the NEW anchor rather than editing the old strings.
    let anchor_base = match refseq.get(anchor..anchor + 1) {
        Some(base) => String::from_utf8_lossy(base).to_string(),
        None => return variant.clone(),
    };
    let (ref_allele, alt_allele) = match &normalized {
        Allele::Ins(inserted) => (
            anchor_base.clone(),
            format!("{}{}", anchor_base, String::from_utf8_lossy(inserted)),
        ),
        Allele::Del(n) => match refseq.get(anchor..anchor + 1 + *n as usize) {
            Some(deleted) => (String::from_utf8_lossy(deleted).to_string(), anchor_base),
            None => return variant.clone(),
        },
        Allele::Ref => return variant.clone(),
    };

    Variant { pos: anchor + 1, ref_allele, alt_allele, ..variant.clone() }
}

fn collapse_identical_records(variants: Vec<Variant>, ref_length: usize) -> Vec<Variant> {
    if variants.is_empty() {
        return Vec::new();
    }

    let mut collapsed = HashMap::new();

    for current_var in variants {
        let pos = if current_var.pos < ref_length {current_var.pos} else {current_var.pos - ref_length};
        let ref_allele = current_var.ref_allele;
        let alt_allele = current_var.alt_allele;
        let variant_type = current_var.variant_type;
        let allele_count = current_var.allele_count;

        let key = (
            pos,
            ref_allele.clone(),
            alt_allele.clone(),
            variant_type.clone(),
        );
        *collapsed.entry(key).or_insert(0) += allele_count;
    }
    collapsed
        .into_iter()
        .map(
            |((pos, ref_allele, alt_allele, variant_type), allele_count)| Variant {
                pos,
                ref_allele,
                alt_allele,
                variant_type,
                allele_count,
                filter: None,
            },
        )
        .collect()
}

/// FILTER values of one record, in output order; empty means PASS.
fn record_filters(
    variant: &Variant,
    read_depth: usize,
    indel_false_threshold: f64,
    skip_indel_artifact: bool,
    second_haplotype: bool,
) -> Vec<String> {
    let allele_frequency = if read_depth == 0 { 0.0 } else { variant.allele_count as f32 / read_depth as f32 };
    let indel_len = (variant.ref_allele.len() as i32 - variant.alt_allele.len() as i32).abs();
    let is_small_indel = variant.variant_type != "SNP" && indel_len < 5;
    // Combine any upstream flag with the indel-artifact check here, rather than letting one filter suppress the other.
    let mut filters: Vec<String> = Vec::new();
    if let Some(existing) = variant.filter.as_deref() {
        if !existing.is_empty() {
            filters.push(existing.to_string());
        }
    }
    if is_small_indel && allele_frequency < indel_false_threshold as f32 && !skip_indel_artifact {
        filters.push("Potential_Artifact".to_string());
    }
    if second_haplotype {
        filters.push(SECOND_HAP_FILTER.to_string());
    }
    filters
}

fn format_vcf_record(
    variant: &Variant,
    read_depth: usize,
    indel_false_threshold: f64,
    skip_indel_artifact: bool,
    rescue: Option<&LinkCall>,
    second_haplotype: bool,
) -> String {
    let allele_frequency = if read_depth == 0 {
        0.0
    } else {
        variant.allele_count as f32 / read_depth as f32
    };

    let mut info = format!("DP={}", read_depth);
    if let Some(link) = rescue {
        info.push_str(&format!(";LINKAGE_RESCUED;LINK={},{:.2}", link.partner_name, link.log10p));
    }
    let format: String = format!("GT:AD:HF");
    let genotype: String = format!("1");
    let sample: String = format!("{}:{}:{}", genotype, variant.allele_count, allele_frequency);

    let filters = record_filters(variant, read_depth, indel_false_threshold, skip_indel_artifact, second_haplotype);
    let filter = if filters.is_empty() {
        "PASS".to_string()
    } else {
        filters.join(";")
    };

    match variant.variant_type.as_str() {
        "SNP" => format!(
            "chrM\t{}\t.\t{}\t{}\t.\t{}\t{}\t{}\t{}",
            variant.pos + 1,
            variant.ref_allele,
            variant.alt_allele,
            filter,
            info,
            format,
            sample
        ),
        "INS" => format!(
            "chrM\t{}\t.\t{}\t{}\t.\t{}\t{}\t{}\t{}",
            variant.pos, variant.ref_allele, variant.alt_allele, filter, info, format, sample
        ),
        "DEL" => format!(
            "chrM\t{}\t.\t{}\t{}\t.\t{}\t{}\t{}\t{}",
            variant.pos, variant.ref_allele, variant.alt_allele, filter, info, format, sample
        ),
        _ => panic!("Unknown variant type"),
    }
}

fn filter_vcf_record(
    variants: &[Variant],
    coverage: &HashMap<usize, usize>,
    minimal_ac: usize,
    hf_threshold: f32,
) -> Vec<Variant> {
    let mut filtered_var = Vec::new();
    for variant in variants{
        let allele_count = variant.allele_count;
        if allele_count < minimal_ac + 1 {
            continue;
        }
        let read_depth = coverage.get(&variant.pos).copied().unwrap_or(0);
        let hf = if read_depth == 0 {
            0.0
        } else {
            variant.allele_count as f32 / read_depth as f32
        };
        if hf < hf_threshold as f32 {
            continue;
        }

        // remove reference Ns
        let ref_allele = variant.ref_allele.as_str();
        if ref_allele.contains("N") {
            continue;
        }
        let alt_allele = variant.alt_allele.as_str();
        if alt_allele.contains("N") {
            continue;
        }
        
        filtered_var.push(variant.clone());
    }
    filtered_var
}

#[derive(Default)]
pub(crate) struct RescuedCalls {
    pub(crate) added: Vec<LinkCall>,
    // Promoted SNVs use the same counts as other graph calls, plus linkage evidence.
    promoted: HashMap<String, LinkCall>,
}

/// Folds accepted linkage calls into the graph calls.
pub(crate) fn merge_link_calls(variants: &[Variant], links: &[LinkCall]) -> (Vec<Variant>, RescuedCalls) {
    let key = |pos: usize, r: &str, a: &str| (pos, r.to_ascii_uppercase(), a.to_ascii_uppercase());
    let by_allele: HashMap<(usize, String, String), &LinkCall> = links
        .iter()
        .map(|l| (key(l.pos, &l.ref_allele, &l.alt_allele), l))
        .collect();
    let mut seen: HashSet<(usize, String, String)> = HashSet::new();
    let mut promoted = HashMap::new();
    let mut merged = variants.to_vec();
    for v in merged.iter_mut().filter(|v| v.variant_type == "SNP") {
        let k = key(v.pos, &v.ref_allele, &v.alt_allele);
        if let Some(l) = by_allele.get(&k) {
            if let Some(old) = v.filter.take().filter(|f| !f.is_empty() && f != "PASS") {
                promoted.insert(generate_variant_name(v), (*l).clone());
                println!(
                    "Linkage rescue cleared FILTER {} on {} (partner {}, log10p {:.2})",
                    old,
                    generate_variant_name(v),
                    l.partner_name,
                    l.log10p
                );
            }
            seen.insert(k);
        }
    }
    let new_calls = links
        .iter()
        .filter(|l| !seen.contains(&key(l.pos, &l.ref_allele, &l.alt_allele)))
        .cloned()
        .collect();
    (merged, RescuedCalls { added: new_calls, promoted })
}

/// A rescued SNV as a matrix/genotyping `Variant`.
fn link_variant(l: &LinkCall) -> Variant {
    Variant {
        pos: l.pos,
        ref_allele: l.ref_allele.clone(),
        alt_allele: l.alt_allele.clone(),
        variant_type: "SNP".to_string(),
        allele_count: l.ac as usize,
        filter: None,
    }
}

fn format_link_record(l: &LinkCall, second_hap: &HashSet<String>) -> String {
    let v = link_variant(l);
    let flagged = second_hap.contains(&generate_variant_name(&v));
    format_vcf_record(&v, l.dp as usize, 0.0, false, Some(l), flagged)
}

// ---- Second haplotype (contamination or mixture) ----

/// VCF FILTER of variants carried by the reads of a second mtDNA haplotype.
pub const SECOND_HAP_FILTER: &str = "Second_haplotype";
/// Linked, well-separated SNV sites at which a second haplotype must differ from the sample's own.
const SECOND_HAP_MIN_SITES: usize = 4;
/// Of those, sites where the sample's own allele is the variant and the second haplotype is REF.
const SECOND_HAP_MIN_REF_SITES: usize = 2;
/// Reads that must carry the second haplotype.
const SECOND_HAP_MIN_READS: usize = 3;
/// Two sites are linked when the same reads carry the non-consensus allele at both (Jaccard).
const SECOND_HAP_LINK_JACCARD: f64 = 0.8;
/// Linked sites closer than this count as one locus.
const SECOND_HAP_MIN_SPACING: usize = 50;
/// A read is assigned when it carries this fraction of the covered block sites; a variant when
/// this fraction of its alt reads are assigned reads.
const SECOND_HAP_FRAC: f64 = 0.8;
const SECOND_HAP_MIN_COVER: usize = 10;
/// Foreign haplotypes are peeled off one round at a time.
const SECOND_HAP_MAX_ROUNDS: usize = 8;
/// From this foreign read fraction on, which haplotype is the sample's own is not reliable.
const SECOND_HAP_AMBIGUOUS_FRAC: f64 = 0.4;
/// A read is foreign without a haplotype of its own when it is REF at this many separated
/// backbone sites, and at this share of the backbone sites it covers.
const FOREIGN_MIN_REF_LOCI: usize = 4;
const FOREIGN_MIN_REF_FRAC: f64 = 0.3;
/// SNVs the remaining reads carry at this frequency form the sample's own backbone.
const BACKBONE_MIN_HF: f64 = 0.95;

/// Reads that are not the sample's own mtDNA, and the variants they carry.
#[derive(Debug, Default, Clone, PartialEq)]
pub(crate) struct SecondHaplotype {
    /// Reads assigned to a foreign haplotype (all haplotypes together).
    pub reads: HashSet<String>,
    /// Variants whose alt allele sits on those reads.
    pub variants: HashSet<String>,
    /// Read -> its foreign haplotype: 2 for the first one found, 3 for the next. 1 is the sample's own.
    pub haplotype_of: HashMap<String, usize>,
    /// Foreign reads that belong to no detected haplotype.
    pub unclustered: HashSet<String>,
}

impl SecondHaplotype {
    /// Every read that is not the sample's own.
    pub fn excluded(&self) -> HashSet<String> {
        self.reads.union(&self.unclustered).cloned().collect()
    }

    /// Number of foreign haplotypes found.
    pub fn n_foreign(&self) -> usize {
        self.haplotype_of.values().copied().max().map_or(0, |h| h - 1)
    }
}

/// Find a second haplotype in a variant x read matrix (NaN missing, 0 REF, 1 ALT).
///
/// The sample's own haplotype is the consensus: ALT where an SNV has HF >= 0.5, REF elsewhere.
/// Reads of a second haplotype are REF at the sample's own (homoplasmic) variants and carry
/// variants of their own, and all of those differences sit on the same reads. So the
/// non-consensus alleles are grouped by the reads that carry them, and a group is a second
/// haplotype when it spans `SECOND_HAP_MIN_SITES` separated sites, `SECOND_HAP_MIN_REF_SITES`
/// of them reversions of the sample's own variants to REF. A lineage that arose inside the
/// sample keeps every homoplasmic variant, so it has no such reversions.
///
/// With several foreign haplotypes, one that is close to the sample's own shares part of those
/// variants and is hidden behind the others, so the search repeats on the reads that are left
/// until no further haplotype is found.
pub(crate) fn detect_second_haplotype(
    matrix: &Array2<f64>,
    variants: &[Variant],
    reads: &[String],
    ref_name: &str,
) -> SecondHaplotype {
    // Column -> number of the foreign haplotype it was assigned to.
    let mut cols: HashMap<usize, usize> = HashMap::new();
    for round in 0..SECOND_HAP_MAX_ROUNDS {
        let left: Vec<usize> = (0..reads.len()).filter(|c| !cols.contains_key(c)).collect();
        let sub = matrix.select(Axis(1), &left);
        let names: Vec<String> = left.iter().map(|&c| reads[c].clone()).collect();
        let found = second_haplotype_round(&sub, variants, &names, ref_name);
        if found.is_empty() {
            break;
        }
        cols.extend(found.into_iter().map(|c| (left[c], round + 2)));
    }
    let taken: HashSet<usize> = cols.keys().copied().collect();
    let loose = unclustered_foreign(matrix, variants, reads, ref_name, &taken);
    if cols.is_empty() && loose.is_empty() {
        return SecondHaplotype::default();
    }

    // Any variant (indels included) whose alt allele sits on the assigned reads.
    let mut flagged = HashSet::new();
    for (row, v) in variants.iter().enumerate() {
        let alt: Vec<usize> = matrix.row(row).iter().enumerate().filter(|(_, x)| **x == 1.0).map(|(c, _)| c).collect();
        let on_second = alt.iter().filter(|c| cols.contains_key(c)).count();
        if alt.len() >= 2 && on_second as f64 >= SECOND_HAP_FRAC * alt.len() as f64 {
            flagged.insert(generate_variant_name(v));
        }
    }
    SecondHaplotype {
        reads: cols.keys().map(|&c| reads[c].clone()).collect(),
        variants: flagged,
        haplotype_of: cols.iter().map(|(&c, &h)| (reads[c].clone(), h)).collect(),
        unclustered: loose.into_iter().map(|c| reads[c].clone()).collect(),
    }
}

/// One round: the columns of `matrix` that belong to a haplotype other than the consensus of its reads.
fn second_haplotype_round(
    matrix: &Array2<f64>,
    variants: &[Variant],
    reads: &[String],
    ref_name: &str,
) -> HashSet<usize> {
    // Candidate rows: SNVs with enough coverage and enough reads carrying the non-consensus allele.
    struct Site { row: usize, pos: usize, own_is_alt: bool, minor: Vec<usize> }
    let mut sites: Vec<Site> = Vec::new();
    for (row, v) in variants.iter().enumerate() {
        if v.variant_type != "SNP" || !is_snp_variant(v) {
            continue;
        }
        let vals = matrix.row(row);
        let alt = vals.iter().filter(|x| **x == 1.0).count();
        let cover = vals.iter().filter(|x| !x.is_nan()).count();
        if cover < SECOND_HAP_MIN_COVER {
            continue;
        }
        let own_is_alt = alt * 2 >= cover;
        let want = if own_is_alt { 0.0 } else { 1.0 };
        let minor: Vec<usize> = vals.iter().enumerate()
            .filter(|(c, x)| **x == want && reads[*c] != ref_name)
            .map(|(c, _)| c)
            .collect();
        if minor.len() >= SECOND_HAP_MIN_READS {
            sites.push(Site { row, pos: v.pos, own_is_alt, minor });
        }
    }
    let n = sites.len();
    if n < SECOND_HAP_MIN_SITES {
        return HashSet::new();
    }

    let mut parent: Vec<usize> = (0..n).collect();
    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    for a in 0..n {
        let set_a: HashSet<usize> = sites[a].minor.iter().copied().collect();
        for b in (a + 1)..n {
            let both = sites[b].minor.iter().filter(|c| set_a.contains(c)).count();
            if both < SECOND_HAP_MIN_READS {
                continue;
            }
            // Carriers of one site that cover the other without carrying its non-consensus allele.
            let only_a = sites[a].minor.iter().filter(|&&c| !matrix[[sites[b].row, c]].is_nan()).count() - both;
            let only_b = sites[b].minor.iter().filter(|&&c| !matrix[[sites[a].row, c]].is_nan()).count() - both;
            if both as f64 / (both + only_a + only_b) as f64 >= SECOND_HAP_LINK_JACCARD {
                let (ra, rb) = (find(&mut parent, a), find(&mut parent, b));
                parent[ra] = rb;
            }
        }
    }
    let mut blocks: HashMap<usize, Vec<usize>> = HashMap::new();
    for a in 0..n {
        let root = find(&mut parent, a);
        blocks.entry(root).or_default().push(a);
    }

    let mut groups: Vec<Vec<usize>> = Vec::new();
    for block in blocks.values() {
        let mut pos: Vec<usize> = block.iter().map(|&a| sites[a].pos).collect();
        pos.sort_unstable();
        let mut loci = 0;
        let mut last: Option<usize> = None;
        for p in pos {
            if last.map_or(true, |l| p - l >= SECOND_HAP_MIN_SPACING) {
                loci += 1;
                last = Some(p);
            }
        }
        let reversions = block.iter().filter(|&&a| sites[a].own_is_alt).count();
        if loci < SECOND_HAP_MIN_SITES || reversions < SECOND_HAP_MIN_REF_SITES {
            continue;
        }
        let mut carried: HashMap<usize, usize> = HashMap::new();
        for &a in block {
            for &c in &sites[a].minor {
                *carried.entry(c).or_default() += 1;
            }
        }
        let members: Vec<usize> = carried.into_iter()
            .filter(|&(c, k)| {
                let covered = block.iter().filter(|&&a| !matrix[[sites[a].row, c]].is_nan()).count();
                k >= 2 && k as f64 >= SECOND_HAP_FRAC * covered as f64
            })
            .map(|(c, _)| c)
            .collect();
        if members.len() >= SECOND_HAP_MIN_READS {
            groups.push(members);
        }
    }
    // Near an even split the consensus flips between the two haplotypes and both form a group:
    // the larger one is the sample's own; on a tie, the one holding the lowest column.
    for g in &mut groups {
        g.sort_unstable();
    }
    groups.sort_by(|a, b| b.len().cmp(&a.len()).then_with(|| a.cmp(b)));
    let total: HashSet<usize> = groups.iter().flatten().copied().collect();
    let skip = if total.len() * 2 > reads.len() { 1 } else { 0 };
    groups.iter().skip(skip).flatten().copied().collect()
}

/// Columns that are not the sample's own mtDNA although they join no foreign haplotype.
///
/// A lineage that arose inside the sample keeps every homoplasmic variant, so a read that is REF
/// at several separated backbone sites comes from elsewhere (another individual, a NUMT), even
/// when it is the only such read. `taken` are the columns already assigned to a foreign haplotype.
fn unclustered_foreign(
    matrix: &Array2<f64>,
    variants: &[Variant],
    reads: &[String],
    ref_name: &str,
    taken: &HashSet<usize>,
) -> HashSet<usize> {
    let left: Vec<usize> = (0..reads.len()).filter(|c| !taken.contains(c) && reads[*c] != ref_name).collect();
    let mut backbone: Vec<(usize, usize)> = Vec::new();
    for (row, v) in variants.iter().enumerate() {
        if v.variant_type != "SNP" || !is_snp_variant(v) {
            continue;
        }
        let (mut alt, mut cover) = (0usize, 0usize);
        for &c in &left {
            let x = matrix[[row, c]];
            if x.is_nan() {
                continue;
            }
            cover += 1;
            if x == 1.0 {
                alt += 1;
            }
        }
        if cover >= SECOND_HAP_MIN_COVER && alt as f64 >= BACKBONE_MIN_HF * cover as f64 {
            backbone.push((v.pos, row));
        }
    }
    // One site per locus, as in the haplotype search.
    backbone.sort_unstable();
    let mut loci: Vec<usize> = Vec::new();
    let mut last: Option<usize> = None;
    for (pos, row) in backbone {
        if last.map_or(true, |l| pos - l >= SECOND_HAP_MIN_SPACING) {
            loci.push(row);
            last = Some(pos);
        }
    }
    left.into_iter()
        .filter(|&c| {
            let (mut refs, mut covered) = (0usize, 0usize);
            for &row in &loci {
                let x = matrix[[row, c]];
                if x.is_nan() {
                    continue;
                }
                covered += 1;
                if x == 0.0 {
                    refs += 1;
                }
            }
            refs >= FOREIGN_MIN_REF_LOCI && refs as f64 >= FOREIGN_MIN_REF_FRAC * covered as f64
        })
        .collect()
}

/// `<out>.read_assignment.tsv`: the haplotype of every read of the first-pass matrix.
/// 1 is the sample's own, 2.. are foreign haplotypes, NA is a foreign read of no haplotype.
fn read_assignment_tsv(reads: &[String], second: &SecondHaplotype) -> String {
    let mut names: Vec<&String> = reads.iter().collect();
    names.sort();
    let mut out = String::from("read\thaplotype\n");
    for name in names {
        let haplotype = match second.haplotype_of.get(name) {
            Some(h) => h.to_string(),
            None if second.unclustered.contains(name) => "NA".to_string(),
            None => "1".to_string(),
        };
        out.push_str(&format!("{name}\t{haplotype}\n"));
    }
    out
}

pub(crate) fn write_vcf(
    variants: &[Variant],
    coverage: &HashMap<usize, usize>,
    output_file: &PathBuf,
    sample_id: &str,
    referencename:&str,
    referencelength:usize,
    indel_false_threshold: f64,
    left_align: bool,
    links: Option<&RescuedCalls>,
    snv_counts: Option<&SnvCounts>,
    indel_artifact_exempt: &HashSet<String>,
    // Variants to label `Second_haplotype`; `None` when the detection is off.
    second_hap: Option<&HashSet<String>>,
    // Extra `##` header lines, written just before the `#CHROM` line.
    extra_header: &[String],
) -> std::io::Result<()> {
    let no_second_hap = HashSet::new();
    let declare_second_hap = second_hap.is_some();
    let second_hap = second_hap.unwrap_or(&no_second_hap);
    let mut file = File::create(Path::new(output_file))?;

    // Write VCF header
    writeln!(file, "##fileformat=VCFv4.2")?;
    writeln!(file, "##reference={}", referencename)?;
    writeln!(file, "##contig=<ID={},length={}>", referencename, referencelength)?;
    if left_align {
        writeln!(file, "##HimitoNormalization=left-aligned")?;
    }
    writeln!(
        file,
        "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Read Depth\">"
    )?;
    if links.is_some() {
        writeln!(
            file,
            "##INFO=<ID=LINKAGE_RESCUED,Number=0,Type=Flag,Description=\"SNV added or promoted to PASS by read-linkage rescue\">"
        )?;
        writeln!(
            file,
            "##INFO=<ID=LINK,Number=2,Type=String,Description=\"Read-linkage rescue: the most strongly linked partner allele and the log10 hypergeometric p of their co-occurrence on co-covering reads\">"
        )?;
    }
    writeln!(
        file,
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    )?;
    writeln!(
        file,
        "##FORMAT=<ID=AD,Number=1,Type=Integer,Description=\"Allele Depth\">"
    )?;
    writeln!(
        file,
        "##FORMAT=<ID=HF,Number=1,Type=Float,Description=\"Heteroplasmic Frequency\">"
    )?;
    writeln!(file, "##FILTER=<ID=PASS,Description=\"All filters passed\">")?;
    writeln!(
        file,
        "##FILTER=<ID=Potential_Artifact,Description=\"Small indel (length < 5 bp) with heteroplasmic frequency < indel_false_threshold\">"
    )?;
    writeln!(
        file,
        "##FILTER=<ID=Strand_bias,Description=\"Alt-supporting reads are significantly skewed toward one strand relative to the reads covering the site\">"
    )?;
    if declare_second_hap {
    writeln!(
        file,
        "##FILTER=<ID={SECOND_HAP_FILTER},Description=\"Alt allele carried by reads of a second mtDNA haplotype in the sample (contamination or mixture): reads that are REF at the sample's own variants and share a linked set of other variants\">"
    )?;
    }
    for line in extra_header {
        writeln!(file, "{line}")?;
    }
    writeln!(
        file,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}",
        sample_id
    )?;

    // Sort variants by position
    let mut sorted_variants = variants.to_vec();
    sorted_variants.sort_by(|a, b| {
        // First compare positions
        a.pos
            .cmp(&b.pos)
            // Then compare variant types (to ensure consistent ordering)
            .then(a.variant_type.cmp(&b.variant_type))
            // Then compare ref alleles
            .then(a.ref_allele.cmp(&b.ref_allele))
            // Then compare alt alleles
            .then(a.alt_allele.cmp(&b.alt_allele))
    });

    let mut sorted_links: Vec<&LinkCall> = links.into_iter().flat_map(|r| &r.added).collect();
    sorted_links.sort_by(|a, b| a.pos.cmp(&b.pos).then(a.alt_allele.cmp(&b.alt_allele)));
    let vcf_pos = |v: &Variant| if v.variant_type == "SNP" { v.pos + 1 } else { v.pos };
    let mut li = 0;
    for variant in sorted_variants {
        while li < sorted_links.len() && sorted_links[li].pos + 1 < vcf_pos(&variant) {
            writeln!(file, "{}", format_link_record(sorted_links[li], second_hap))?;
            li += 1;
        }
        let name = generate_variant_name(&variant);
        let skip = indel_artifact_exempt.contains(&name);
        // An indel can share a coverage key with an SNV. Never overwrite the graph depth.
        let depth = snv_counts.and_then(|c| c.counts(&variant)).map(|(_, dp)| dp)
            .unwrap_or_else(|| coverage.get(&variant.pos).copied().unwrap_or(0));
        writeln!(
            file,
            "{}",
            format_vcf_record(&variant, depth, indel_false_threshold, skip,
                links.and_then(|r| r.promoted.get(&name)), second_hap.contains(&name))
        )?;
    }
    for l in &sorted_links[li..] {
        writeln!(file, "{}", format_link_record(l, second_hap))?;
    }

    Ok(())
}

pub fn generate_variant_name(variant: &Variant) -> String {
    if variant.variant_type == "SNP" {
        format!("m.{}{}>{}", variant.pos + 1, variant.ref_allele, variant.alt_allele)
    } else {
        format!("m.{}{}>{}", variant.pos, variant.ref_allele, variant.alt_allele)
    }
}

pub fn construct_matrix(
    read_record: &HashMap<String, Vec<serde_json::Value>>,
    cover_record: &HashMap<String, HashSet<String>>,
    variants: &[Variant],
    include_uncalled_reads: bool,
) -> (Array2<f64>, Vec<Variant>, Vec<String>) {
    let read_set: HashSet<String> = if include_uncalled_reads {
        cover_record.values().flatten().cloned().collect()
    } else {
        variants.iter().filter_map(|v| cover_record.get(&generate_variant_name(v)))
            .flatten().cloned().collect()
    };
    let mut read_vec: Vec<String> = read_set.into_iter().collect();
    read_vec.sort();

    let read_set_dict: HashMap<String, usize> = read_vec
        .iter()
        .enumerate()
        .map(|(i, read)| (read.clone(), i))
        .collect();

    let mut var_vec: Vec<Variant> = variants.to_vec();
    var_vec.sort_by(|a, b| {
        a.pos
            .cmp(&b.pos)
            .then(a.ref_allele.cmp(&b.ref_allele))
            .then(a.alt_allele.cmp(&b.alt_allele))
    });

    let var_record_dict: HashMap<String, usize> = var_vec
        .iter()
        .enumerate()
        .map(|(i, var)| (generate_variant_name(var), i))
        .collect();

    // NaN = missing coverage; 0 = ref; 1 = alt
    let mut matrix = Array2::<f64>::from_elem((var_vec.len(), read_vec.len()), f64::NAN);

    for var in &var_vec {
        let name = generate_variant_name(var);
        let r_index = *var_record_dict.get(&name).unwrap();
        let alt = alt_reads(read_record, &name);
        for read in cover_record.get(&name).into_iter().flatten() {
            if let Some(c_index) = read_set_dict.get(read) {
                matrix[[r_index, *c_index]] = if alt.contains(read.as_str()) {
                    1.0
                } else {
                    0.0
                };
            }
        }
    }

    (matrix, var_vec, read_vec)
}

// ---- BAM genotyping ----

/// `(start0, ref, alt)` where `start0` is the 0-based index of REF's first base on the reference.
fn allele_span(v: &Variant) -> (usize, &str, &str) {
    let start0 = if v.variant_type == "SNP" { v.pos } else { v.pos - 1 };
    (start0, v.ref_allele.as_str(), v.alt_allele.as_str())
}

/// Bases added on each side of a genotyping site before the homopolymer push-out.
const GENOTYPE_FLANK: usize = 10;
/// Extra read bases kept on each side of the aligned window.
const GENOTYPE_SLACK: usize = 4;
/// ONT noise gate: a read segment whose best edit distance exceeds this is unusable.
const GENOTYPE_MAX_ED_ONT: u32 = 4;

fn is_ont(data_type: &str) -> bool {
    matches!(data_type, "ont-r9" | "ont-r10" | "ont-denoised")
}

/// Linkage rescue runs by default on ONT; PacBio needs `--linkage-rescue`. `--no-linkage-rescue` always wins.
pub fn resolve_linkage_rescue(data_type: &str, enable: bool, disable: bool) -> bool {
    !disable && (enable || is_ont(data_type))
}

/// Reference window `[left, right)` of a site span `[start, end)`: widened by `GENOTYPE_FLANK`, pushed out of
/// any homopolymer it ends in, then padded by 2. ONT final genotyping can
/// use a truncated flank at the ends of the linear BAM reference.
fn genotype_window(refseq: &[u8], sites_span: (usize, usize), clip_ends: bool) -> Option<(usize, usize)> {
    let len = refseq.len() as isize;
    let mut left = sites_span.0 as isize - GENOTYPE_FLANK as isize;
    let mut right = sites_span.1 as isize + GENOTYPE_FLANK as isize;
    while 0 < left && left < len && refseq[left as usize] == refseq[left as usize - 1] {
        left -= 1;
    }
    while 0 < right && right < len && refseq[right as usize] == refseq[right as usize - 1] {
        right += 1;
    }
    let (left, right) = (left - 2, right + 2);
    if sites_span.1 > refseq.len() || (!clip_ends && (left < 0 || right > len)) {
        None
    } else {
        Some((left.max(0) as usize, right.min(len) as usize))
    }
}

/// Indices into `variants` grouped into genotyping sites by overlapping REF spans; SNPs and indels never share one.
fn group_sites(variants: &[Variant]) -> Vec<Vec<usize>> {
    let mut sites: Vec<Vec<usize>> = Vec::new();
    for want_indel in [false, true] {
        let mut idx: Vec<usize> = (0..variants.len())
            .filter(|&i| {
                if variants[i].variant_type != "SNP" && variants[i].pos == 0 {
                    return false;
                }
                let (_, r, a) = allele_span(&variants[i]);
                (r.len() != a.len()) == want_indel
            })
            .collect();
        idx.sort_by_key(|&i| allele_span(&variants[i]).0); // stable
        let mut cur: Vec<usize> = Vec::new();
        let mut cur_end = 0usize;
        for i in idx {
            let (start, r, _) = allele_span(&variants[i]);
            let end = start + r.len();
            if !cur.is_empty() && start < cur_end {
                cur.push(i);
                cur_end = cur_end.max(end);
            } else {
                if !cur.is_empty() {
                    sites.push(std::mem::take(&mut cur));
                }
                cur.push(i);
                cur_end = end;
            }
        }
        if !cur.is_empty() {
            sites.push(cur);
        }
    }
    sites
}

/// Outcome of scoring one read segment at one site.
#[derive(Debug, Clone, PartialEq, Eq)]
enum SegCall {
    /// Best distance exceeds `max_ed`: the read is too noisy here to say.
    TooNoisy,
    /// Indices into the site's haplotype list tied at the minimum distance.
    Best(BTreeSet<usize>),
}

fn unit_edit_cost(a: u8, b: u8) -> i32 {
    if a == b { 0 } else { -1 }
}

type EditAligner = bio::alignment::pairwise::Aligner<fn(u8, u8) -> i32>;

thread_local! {
    // One aligner per rayon worker thread (its DP buffers are reused).
    static EDIT_ALIGNER: std::cell::RefCell<EditAligner> = std::cell::RefCell::new(
        bio::alignment::pairwise::Aligner::with_capacity(
            64, 64, 0, -1, unit_edit_cost as fn(u8, u8) -> i32,
        )
    );
}

/// Infix edit distance of each haplotype against `seg`: the haplotype is aligned end to end.
fn score_segment(haps: &[Vec<u8>], seg: &[u8], max_ed: u32) -> SegCall {
    if haps.is_empty() {
        return SegCall::TooNoisy;
    }
    let dists: Vec<u32> = EDIT_ALIGNER.with(|al| {
        let mut al = al.borrow_mut();
        haps.iter()
            .map(|h| (-al.semiglobal(h, seg).score).max(0) as u32)
            .collect()
    });
    let best = *dists.iter().min().unwrap();
    if best > max_ed {
        return SegCall::TooNoisy;
    }
    SegCall::Best(
        dists
            .iter()
            .enumerate()
            .filter(|(_, &d)| d == best)
            .map(|(i, _)| i)
            .collect(),
    )
}

/// One genotyping site: a window on the reference and the haplotypes scored inside it.
struct GenoSite {
    left: usize,
    right: usize,
    members: Vec<usize>,
    /// REF, then the haplotype of each member in order.
    haps: Vec<Vec<u8>>,
}

/// Per (site, read) evidence merged over all of the read's usable alignments.
#[derive(Default)]
struct SiteAcc {
    /// Hap indices that were the unique best of some alignment.
    winners: BTreeSet<usize>,
    /// Union of the best sets of all usable alignments.
    any_best: BTreeSet<usize>,
}

fn build_geno_sites(refseq: &[u8], variants: &[Variant], clip_ends: bool) -> Vec<GenoSite> {
    let mut sites = Vec::new();
    for members in group_sites(variants) {
        let spans: Vec<(usize, &str, &str)> =
            members.iter().map(|&i| allele_span(&variants[i])).collect();
        let lo = spans.iter().map(|s| s.0).min().unwrap();
        let hi = spans.iter().map(|s| s.0 + s.1.len()).max().unwrap();
        let (left, right) = match genotype_window(refseq, (lo, hi), clip_ends) {
            Some(w) => w,
            None => continue, // crosses the circular origin: left NaN
        };
        let mut haps = vec![refseq[left..right].to_vec()];
        for &(s, r, a) in &spans {
            let mut h = refseq[left..s].to_vec();
            h.extend_from_slice(a.as_bytes());
            h.extend_from_slice(&refseq[s + r.len()..right]);
            haps.push(h);
        }
        sites.push(GenoSite { left, right, members, haps });
    }
    sites.sort_by_key(|s| s.left);
    sites
}

/// Score one alignment against every site whose window it fully spans.
fn score_record_at_sites(
    rec: &BamRecord,
    sites: &[GenoSite],
    lefts: &[usize],
    max_ed: u32,
) -> Vec<(usize, SegCall)> {
    let mut out = Vec::new();
    let rs = rec.pos().max(0) as usize;
    let re = rec.reference_end().max(0) as usize;
    let k0 = lefts.partition_point(|&l| l < rs);
    if k0 >= sites.len() || sites[k0].left >= re {
        return out;
    }
    let pairs: Vec<[i64; 2]> = rec.aligned_pairs().collect(); // matches only: [qpos, rpos]
    if pairs.is_empty() {
        return out;
    }
    let seq = rec.seq().as_bytes().to_ascii_uppercase();
    for k in k0..sites.len() {
        let site = &sites[k];
        if site.left >= re {
            break;
        }
        if site.right > re {
            continue;
        }
        let a = pairs.partition_point(|p| (p[1] as usize) < site.left);
        let b = pairs.partition_point(|p| (p[1] as usize) < site.right);
        if b <= a {
            continue;
        }
        let q_lo = pairs[a..b].iter().map(|p| p[0]).min().unwrap() as usize;
        let q_hi = pairs[a..b].iter().map(|p| p[0]).max().unwrap() as usize;
        let qa = q_lo.saturating_sub(GENOTYPE_SLACK);
        let qb = (q_hi + 1 + GENOTYPE_SLACK).min(seq.len());
        out.push((k, score_segment(&site.haps, &seq[qa..qb], max_ed)));
    }
    out
}

/// Re-genotype `variants` in every read of `bam` by local realignment against the REF.
fn genotype_from_bam(
    bam: &Path,
    refseq: &[u8],
    ref_name: &str,
    variants: &[Variant],
    max_ed: u32,
    clip_ends: bool,
) -> (HashMap<String, Vec<serde_json::Value>>, HashMap<String, HashSet<String>>) {
    const BATCH: usize = 4096;
    let sites = build_geno_sites(refseq, variants, clip_ends);
    let lefts: Vec<usize> = sites.iter().map(|s| s.left).collect();

    let mut qname_ids: HashMap<String, u32> = HashMap::new();
    let mut qnames: Vec<String> = Vec::new();
    let mut acc: HashMap<(u32, u32), SiteAcc> = HashMap::new();

    let mut reader = BamReader::from_path(bam).unwrap_or_else(|e| {
        eprintln!("Error: cannot open genotyping BAM {}: {}", bam.display(), e);
        std::process::exit(1);
    });
    // An unknown contig leaves every site without callable reads.
    let target_tid: Option<i32> = match reader.header().tid(ref_name.as_bytes()) {
        Some(t) => Some(t as i32),
        None => {
            eprintln!(
                "Warning: reference contig '{}' not found in genotyping BAM {}; skipping all reads",
                ref_name,
                bam.display()
            );
            None
        }
    };

    let mut flush = |batch: &mut Vec<BamRecord>| {
        let scored: Vec<(String, Vec<(usize, SegCall)>)> = batch
            .par_iter()
            .map(|rec| {
                (
                    String::from_utf8_lossy(rec.qname()).to_string(),
                    score_record_at_sites(rec, &sites, &lefts, max_ed),
                )
            })
            .collect();
        batch.clear();
        for (qname, calls) in scored {
            if calls.is_empty() {
                continue;
            }
            let qid = *qname_ids.entry(qname.clone()).or_insert_with(|| {
                qnames.push(qname.clone());
                (qnames.len() - 1) as u32
            });
            for (k, call) in calls {
                if let SegCall::Best(set) = call {
                    let e = acc.entry((k as u32, qid)).or_default();
                    if set.len() == 1 {
                        e.winners.extend(set.iter().copied());
                    }
                    e.any_best.extend(set);
                }
            }
        }
    };

    let mut batch: Vec<BamRecord> = Vec::with_capacity(BATCH);
    for rec in reader.records() {
        let rec = rec.expect("failed to read genotyping BAM record");
        let Some(tid) = target_tid else { continue };
        if rec.is_unmapped() || rec.is_secondary() || rec.seq_len() == 0 || rec.tid() != tid {
            continue;
        }
        // The FASTA ID identifies the reference path in the graph.
        if rec.qname() == ref_name.as_bytes() {
            continue;
        }
        batch.push(rec);
        if batch.len() >= BATCH {
            flush(&mut batch);
        }
    }
    flush(&mut batch);

    // Merge per (site, read): one unique winner decides; several disagreeing winners -> missing;
    // no winner -> REF unless the variant tied for best somewhere (missing).
    let mut read_record: HashMap<String, Vec<serde_json::Value>> = HashMap::new();
    let mut cover_record: HashMap<String, HashSet<String>> = HashMap::new();
    for v in variants {
        let name = generate_variant_name(v);
        read_record.entry(name.clone()).or_default();
        cover_record.entry(name).or_default();
    }
    let mut keys: Vec<(u32, u32)> = acc.keys().copied().collect();
    keys.sort_unstable(); // deterministic output order
    for key in keys {
        let a = &acc[&key];
        let site = &sites[key.0 as usize];
        let qname = &qnames[key.1 as usize];
        let call_for = |j: usize| -> Option<bool> {
            if a.winners.is_empty() {
                if a.any_best.contains(&(j + 1)) { None } else { Some(false) }
            } else if a.winners.len() > 1 {
                None
            } else {
                Some(a.winners.contains(&(j + 1)))
            }
        };
        for (j, &vi) in site.members.iter().enumerate() {
            if let Some(is_alt) = call_for(j) {
                let name = generate_variant_name(&variants[vi]);
                cover_record.get_mut(&name).unwrap().insert(qname.clone());
                if is_alt {
                    read_record.get_mut(&name).unwrap().push(serde_json::json!(qname));
                }
            }
        }
    }
    (read_record, cover_record)
}

fn write_matrix_to_csv<P: AsRef<Path>>(
    matrix: &Array2<f64>,
    var_record: &[Variant],
    read_set: &[String],
    path: P
) -> Result<(), Box<dyn Error>> {
    // Create a file and CSV writer
    let file = File::create(path)?;
    let mut writer = Writer::from_writer(file);
    
    // Prepare header row (with empty cell for the corner)
    let mut header = vec!["variant".to_string()];
    header.extend(read_set.iter().cloned());
    
    // Write header
    writer.write_record(&header)?;
    
    // Write each row with its row name
    for (row_idx, variants) in var_record.iter().enumerate() {
        let var_name = generate_variant_name(variants);
        let mut row = vec![var_name.clone()];
        
        // Add the values from the matrix: empty string for missing (NaN)
        for col_idx in 0..matrix.ncols() {
            let v = matrix[[row_idx, col_idx]];
            if v.is_nan() {
                row.push(String::new());
            } else {
                row.push(v.to_string());
            }
        }
        
        writer.write_record(&row)?;
    }
    
    // Flush and finish
    writer.flush()?;
    Ok(())
}

fn alt_frequency(vector: ndarray::ArrayView1<f64>) -> f64 {
    let covered: Vec<f64> = vector.iter().filter(|x| !x.is_nan()).copied().collect();
    if covered.is_empty() {
        return 0.0;
    }
    covered.iter().sum::<f64>() / covered.len() as f64
}

/// Build a map from read name (BAM qname) to strand, using primary, mapped alignments only.
fn build_strand_map(bam_file: &Path) -> (HashMap<String, bool>, f64) {
    let mut bam = BamReader::from_path(bam_file)
        .unwrap_or_else(|e| panic!("Failed to open BAM {:?}: {}", bam_file, e));
    let mut strand_map = HashMap::new();
    let (mut fwd, mut rev) = (0usize, 0usize);

    for result in bam.records() {
        let record = match result {
            Ok(r) => r,
            Err(_) => continue,
        };
        if record.is_secondary() || record.is_supplementary() || record.is_unmapped() {
            continue;
        }
        let name = String::from_utf8_lossy(record.qname()).to_string();
        let is_reverse = record.is_reverse();
        if is_reverse { rev += 1; } else { fwd += 1; }
        strand_map.insert(name, is_reverse);
    }

    let total = fwd + rev;
    let fwd_frac = if total == 0 { 0.5 } else { fwd as f64 / total as f64 };
    (strand_map, fwd_frac)
}

/// Two-sided binomial p-value that the alt reads' fwd/rev split deviates from the expected forward fraction.
pub(crate) fn strand_bias_pvalue(fwd: usize, rev: usize, expected_fwd_frac: f64) -> f64 {
    let n = (fwd + rev) as u64;
    if n == 0 {
        return 1.0;
    }
    // clamp away from 0/1 so the distribution is well defined
    let p = expected_fwd_frac.clamp(1e-6, 1.0 - 1e-6);
    let binom = Binomial::new(p, n).unwrap();
    let k = fwd as u64;
    let lower = binom.cdf(k);                                  // P(X <= k)
    let upper = if k == 0 { 1.0 } else { binom.sf(k - 1) };    // P(X >= k)
    (2.0 * lower.min(upper)).min(1.0)
}

/// Strand skew: the binomial test against `null_frac` is significant AND the forward fraction is at least
/// `STRAND_BIAS_MIN_EFFECT` away from it. Used by both denoisers; `filter_strand_bias` and the BAM
/// recount apply the same test via `StrandEvidence::skew`, whose values they also log.
pub(crate) fn is_strand_skewed(fwd: usize, rev: usize, null_frac: f64, p_threshold: f64) -> bool {
    strand_bias_pvalue(fwd, rev, null_frac) < p_threshold
        && (fwd as f64 / (fwd + rev) as f64 - null_frac).abs() >= STRAND_BIAS_MIN_EFFECT
}

/// Minimum |alt forward fraction - null| for a significant strand split to count as skew.
const STRAND_BIAS_MIN_EFFECT: f64 = 0.20;

/// Fewer strand-resolved alt reads than this: too little evidence, the variant is kept untested.
const STRAND_MIN_READS: usize = 2;
/// Fewest strand-resolved covering reads for the site-local null; below it the library fraction is used.
const STRAND_LOCAL_MIN_READS: usize = 20;
/// Under `StrandBiasAction::Drop`, strand-skewed SNPs below this HF are dropped instead of flagged.
const STRAND_BIAS_DROP_MAX_HF: f64 = 0.10;

/// What `filter_strand_bias` does with a variant it finds strand-skewed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum StrandBiasAction {
    Flag,
    /// Additionally REMOVE strand-skewed low-VAF SNPs outright.
    Drop,
}

/// Names of the reads carrying `name`'s alt.
pub(crate) fn alt_reads<'a>(read_record: &'a HashMap<String, Vec<serde_json::Value>>, name: &str) -> HashSet<&'a str> {
    read_record
        .get(name)
        .map(|reads| reads.iter().filter_map(|r| r.as_str()).collect())
        .unwrap_or_default()
}

/// `(forward, reverse)` counts of `reads`; reads absent from `strand_map` are not counted.
fn strand_counts<'a>(reads: impl Iterator<Item = &'a str>, strand_map: &HashMap<String, bool>) -> (usize, usize) {
    let (mut fwd, mut rev) = (0, 0);
    for r in reads {
        match strand_map.get(r) {
            Some(true) => rev += 1,
            Some(false) => fwd += 1,
            None => {}
        }
    }
    (fwd, rev)
}

/// Strand split of a variant's alt reads, and the forward fraction an unbiased alt would show.
struct StrandEvidence {
    fwd: usize,
    rev: usize,
    null_frac: f64,
}

impl StrandEvidence {
    /// The null is the strand mix of the covering reads WITHOUT the alt, or `library_frac` when they are too few.
    fn new(
        alt: &HashSet<&str>,
        cover: Option<&HashSet<String>>,
        strand_map: &HashMap<String, bool>,
        library_frac: f64,
    ) -> Self {
        let (fwd, rev) = strand_counts(alt.iter().copied(), strand_map);
        let others = cover.into_iter().flatten().map(String::as_str).filter(|r| !alt.contains(r));
        let (cfwd, crev) = strand_counts(others, strand_map);
        let null_frac = if cfwd + crev >= STRAND_LOCAL_MIN_READS {
            cfwd as f64 / (cfwd + crev) as f64
        } else {
            library_frac
        };
        StrandEvidence { fwd, rev, null_frac }
    }

    fn total(&self) -> usize {
        self.fwd + self.rev
    }

    /// `(alt_frac, effect, p)`: the alt forward fraction, its distance from the null, and the binomial p.
    fn skew(&self) -> (f64, f64, f64) {
        let alt_frac = self.fwd as f64 / self.total() as f64;
        let effect = (alt_frac - self.null_frac).abs();
        (alt_frac, effect, strand_bias_pvalue(self.fwd, self.rev, self.null_frac))
    }
}

/// Flags variants whose alt reads are strand-skewed (significant and at least `STRAND_BIAS_MIN_EFFECT`);
/// under `Drop`, skewed SNPs below `STRAND_BIAS_DROP_MAX_HF` are removed instead.
/// Near-homoplasmic variants (HF >= `homoplasmic_frequency_threshold`) are kept untested.
fn filter_strand_bias(
    variants: &[Variant],
    matrix: &Array2<f64>,
    read_record: &HashMap<String, Vec<serde_json::Value>>,
    strand_map: &HashMap<String, bool>,
    cover_record: &HashMap<String, HashSet<String>>,
    coverage: &HashMap<usize, usize>,
    library_frac: f64,
    p_threshold: f64,
    homoplasmic_frequency_threshold: f64,
    action: StrandBiasAction,
) -> (Vec<Variant>, Array2<f64>) {
    let mut keep_idx = Vec::new();
    let mut kept = Vec::new();

    for (i, variant) in variants.iter().enumerate() {
        let mut variant = variant.clone();
        let name = generate_variant_name(&variant);

        let depth = coverage.get(&variant.pos).copied().unwrap_or(0);
        let hf = if depth == 0 { 0.0 } else { variant.allele_count as f64 / depth as f64 };
        if hf < homoplasmic_frequency_threshold {
            let ev = StrandEvidence::new(&alt_reads(read_record, &name), cover_record.get(&name), strand_map, library_frac);
            if ev.total() >= STRAND_MIN_READS {
                let (alt_frac, effect, p_value) = ev.skew();
                if p_value < p_threshold && effect >= STRAND_BIAS_MIN_EFFECT {
                    if action == StrandBiasAction::Drop
                        && variant.variant_type == "SNP"
                        && hf < STRAND_BIAS_DROP_MAX_HF
                    {
                        println!(
                            "Strand-biased (dropped), {:?}, fwd={}, rev={}, alt_frac={:.3}, null_frac={:.3}, hf={:.4}, p={:.3e}",
                            name, ev.fwd, ev.rev, alt_frac, ev.null_frac, hf, p_value
                        );
                        continue;
                    }
                    // Flag but keep: the VCF FILTER combines this with the other filters.
                    variant.filter = Some("Strand_bias".to_string());
                    println!(
                        "Strand-biased (flagged, kept), {:?}, fwd={}, rev={}, alt_frac={:.3}, null_frac={:.3}, p={:.3e}",
                        name, ev.fwd, ev.rev, alt_frac, ev.null_frac, p_value
                    );
                }
            }
        }
        keep_idx.push(i);
        kept.push(variant);
    }

    let filtered_matrix = matrix.select(Axis(0), &keep_idx);
    (kept, filtered_matrix)
}

fn is_strand_flagged_indel(v: &Variant) -> bool {
    v.variant_type != "SNP" && v.filter.as_deref() == Some("Strand_bias")
}

/// Retest `Strand_bias`-flagged indels on BAM-genotyped alt/cover reads; a balanced split clears the flag.
fn recount_indel_strand_bias(
    variants: &[Variant],
    bam_read_record: &HashMap<String, Vec<serde_json::Value>>,
    bam_cover_record: &HashMap<String, HashSet<String>>,
    strand_map: &HashMap<String, bool>,
    library_frac: f64,
    p_threshold: f64,
) -> Vec<Variant> {
    let mut out = variants.to_vec();
    for variant in out.iter_mut().filter(|v| is_strand_flagged_indel(v)) {
        let name = generate_variant_name(variant);
        let alt = alt_reads(bam_read_record, &name);
        let ev = StrandEvidence::new(&alt, bam_cover_record.get(&name), strand_map, library_frac);
        if ev.total() < STRAND_MIN_READS {
            println!(
                "Strand-bias BAM recount, {:?}, BAM alt reads={} < {}: kept flagged",
                name, ev.total(), STRAND_MIN_READS
            );
            continue;
        }
        let (alt_frac, effect, p_value) = ev.skew();
        let cleared = p_value >= p_threshold || effect < STRAND_BIAS_MIN_EFFECT;
        println!(
            "Strand-bias BAM recount, {:?}, BAM fwd={}, rev={}, alt_frac={:.3}, null_frac={:.3}, effect={:.3}, p={:.3e}: {}",
            name, ev.fwd, ev.rev, alt_frac, ev.null_frac, effect, p_value,
            if cleared { "cleared" } else { "kept flagged" }
        );
        if cleared {
            variant.filter = None;
        }
    }
    out
}

/// Genotype only the `Strand_bias`-flagged indels in `bam` and retest their strand split there.
fn recount_flagged_indels_from_bam(
    variants: &[Variant],
    bam: &Path,
    strand_map: &HashMap<String, bool>,
    library_frac: f64,
    refseq: &[u8],
    ref_name: &str,
    p_threshold: f64,
) -> Vec<Variant> {
    let flagged: Vec<Variant> = variants.iter().filter(|v| is_strand_flagged_indel(v)).cloned().collect();
    if flagged.is_empty() {
        return variants.to_vec();
    }
    // Ungated: the matrix noise gate must not move the VCF.
    let (read_record, cover_record) = genotype_from_bam(bam, refseq, ref_name, &flagged, u32::MAX, false);
    println!(
        "Strand-bias BAM recount: {} flagged indel(s) from {} (forward fraction {:.3})",
        flagged.len(),
        bam.display(),
        library_frac
    );
    recount_indel_strand_bias(variants, &read_record, &cover_record, strand_map, library_frac, p_threshold)
}

// ---- adaptive permutation ----

/// Stop drawing for a variant once this many null draws reached its observation.
const PERM_STOP_AFTER: u32 = 10;
/// Floor-resolving target: `PERM_HEADROOM * m / (alpha * k0)` rounds, so the floor p clears BH.
const PERM_HEADROOM: f64 = 5.0;
/// Cap on the rounds of any one variant.
const PERM_MAX_ROUNDS: usize = 100_000;
/// Base RNG seed; each variant's stream is this XOR a hash of its name.
const PERM_SEED: u64 = 42;
/// Draws per batch; the early-stop test runs between batches.
const PERM_BATCH: u32 = 100;
/// Most floor-resolving passes (each only ever raises the target).
const PERM_MAX_STAGE2_PASSES: usize = 5;
/// Majority-lineage exemption: SNPs at or above this HF and `COOC_EXEMPT_MIN_AC` skip the test.
const COOC_EXEMPT_HF: f64 = 0.10;
const COOC_EXEMPT_MIN_AC: usize = 20;

/// PacBio hot-allele error rate and noise tail of the depth-aware AC floor T(DP).
const PB_HOT_ERR: f64 = 0.002;
const PB_NOISE_TAIL: f64 = 0.002;
/// PacBio co-occurrence partners closer than this (bp, circular) are ignored.
const PB_PARTNER_MIN_DIST: usize = 20;

/// T(DP): the smallest k with P(Poisson(PB_HOT_ERR * DP) >= k) < PB_NOISE_TAIL, at least 3.
fn pb_noise_threshold(dp: usize) -> usize {
    let lambda = PB_HOT_ERR * dp as f64;
    // `Poisson::new` rejects a zero rate; the floor applies.
    if lambda == 0.0 {
        return 3;
    }
    let pois = Poisson::new(lambda).expect("PB_HOT_ERR * dp is a valid Poisson rate");
    // P(X >= k) = 1 - F(k - 1), which reaches 0, so the search ends.
    (1..).find(|&k: &usize| 1.0 - pois.cdf((k - 1) as u64) < PB_NOISE_TAIL).unwrap().max(3)
}

/// A genotype row as bitsets over reads.
struct BitRow {
    alt: Vec<u64>,
    cov: Vec<u64>,
    /// Indices of the covered reads: the pool a shuffle draws its alt reads from.
    covered_idx: Vec<u32>,
    n_alt: u32,
}

impl BitRow {
    fn from_row(row: &[f64]) -> BitRow {
        let words = (row.len() + 63) / 64;
        let mut alt = vec![0u64; words];
        let mut cov = vec![0u64; words];
        let mut covered_idx = Vec::new();
        let mut n_alt = 0u32;
        for (j, &v) in row.iter().enumerate() {
            if v.is_nan() {
                continue;
            }
            cov[j >> 6] |= 1u64 << (j & 63);
            covered_idx.push(j as u32);
            if v > 0.5 {
                alt[j >> 6] |= 1u64 << (j & 63);
                n_alt += 1;
            }
        }
        BitRow { alt, cov, covered_idx, n_alt }
    }
}

/// Jaccard of the alt reads of a (possibly shuffled) row `x` and row `y`, over the reads both cover.
#[inline]
fn jaccard_bits(x_alt: &[u64], x_cov: &[u64], y: &BitRow) -> f64 {
    let mut inter = 0u32;
    let mut union = 0u32;
    for w in 0..x_alt.len() {
        inter += (x_alt[w] & y.alt[w]).count_ones();
        union += ((x_alt[w] & y.cov[w]) | (y.alt[w] & x_cov[w])).count_ones();
    }
    if union == 0 {
        0.0
    } else {
        inter as f64 / union as f64
    }
}

/// Mitochondrial reference length (circular) for partner distance.
const MT_LEN: usize = 16569;

fn circ_dist(a: usize, b: usize) -> usize {
    let d = a.abs_diff(b);
    d.min(MT_LEN.saturating_sub(d))
}

fn is_snp_variant(v: &Variant) -> bool {
    v.ref_allele.len() == 1 && v.alt_allele.len() == 1
}

/// Co-occurrence partners of each `tested` row: every other row, except on PacBio, where only SNPs with
/// AC >= T(DP) that are not `Strand_bias`-flagged and at least `PB_PARTNER_MIN_DIST` away qualify.
fn partners_of(
    tested: &[usize],
    variants: &[Variant],
    coverage: &HashMap<usize, usize>,
    data_type: &str,
) -> Vec<Vec<usize>> {
    let pacbio = data_type == "pacbio";
    let pool: Vec<usize> = (0..variants.len())
        .filter(|&j| {
            let v = &variants[j];
            !pacbio
                || (is_snp_variant(v)
                    && v.filter.as_deref() != Some("Strand_bias")
                    && v.allele_count >= pb_noise_threshold(coverage.get(&v.pos).copied().unwrap_or(0)))
        })
        .collect();
    let min_dist = if pacbio { PB_PARTNER_MIN_DIST } else { 0 };
    tested
        .iter()
        .map(|&i| {
            pool.iter()
                .copied()
                .filter(|&j| j != i && circ_dist(variants[i].pos, variants[j].pos) >= min_dist)
                .collect()
        })
        .collect()
}

/// The co-occurrence statistic: summed Jaccard of row `x` against its `partners`.
#[inline]
fn sum_jaccard_bits(x_alt: &[u64], x_cov: &[u64], partners: &[usize], rows: &[BitRow]) -> f64 {
    partners.iter().map(|&j| jaccard_bits(x_alt, x_cov, &rows[j])).sum()
}

/// Shuffle a row's alt calls among its covered reads (uncovered reads stay uncovered) into `out_alt`.
fn shuffle_bits(
    row: &BitRow,
    scratch: &mut Vec<u32>,
    out_alt: &mut [u64],
    rng: &mut impl rand::Rng,
) {
    scratch.clear();
    scratch.extend_from_slice(&row.covered_idx);
    out_alt.fill(0);
    let len = scratch.len();
    for t in 0..row.n_alt as usize {
        let j = rng.random_range(t..len);
        scratch.swap(t, j);
        let r = scratch[t] as usize;
        out_alt[r >> 6] |= 1u64 << (r & 63);
    }
}

fn fnv1a64(bytes: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf29ce484222325;
    for &b in bytes {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    h
}

/// Null draws of one tested variant: how many reached the observation, out of how many.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct PermOutcome {
    exceed: u32,
    draws: u32,
}

impl PermOutcome {
    fn p_value(&self) -> f64 {
        (self.exceed + 1) as f64 / (self.draws + 1) as f64
    }
}

struct PermState {
    rng: rand::rngs::StdRng,
    exceed: u32,
    draws: u32,
}

/// Permutation null of each `tested` row (one outcome each, same order) against its `partners` (one list per
/// tested row). Stage 1 draws up to `min_rounds` per variant, stopping early after `PERM_STOP_AFTER`
/// exceedances; stage 2 extends the variants still at the p floor (no exceedance) until that floor can pass
/// BH at `alpha`.
fn adaptive_permutation(
    matrix: &Array2<f64>,
    tested: &[usize],
    partners: &[Vec<usize>],
    names: &[String],
    min_rounds: usize,
    alpha: f64,
) -> Vec<PermOutcome> {
    use rand::SeedableRng;
    let started = std::time::Instant::now();
    let m = tested.len();
    if m == 0 || min_rounds == 0 {
        return vec![PermOutcome { exceed: 0, draws: 0 }; m];
    }
    let bits: Vec<BitRow> = matrix.outer_iter().map(|r| BitRow::from_row(&r.to_vec())).collect();
    let words = bits.first().map_or(0, |b| b.alt.len());
    let obs: Vec<f64> = tested
        .iter()
        .zip(partners)
        .map(|(&i, p)| sum_jaccard_bits(&bits[i].alt, &bits[i].cov, p, &bits))
        .collect();
    let mut states: Vec<PermState> = tested
        .iter()
        .map(|&i| PermState {
            rng: rand::rngs::StdRng::seed_from_u64(PERM_SEED ^ fnv1a64(names[i].as_bytes())),
            exceed: 0,
            draws: 0,
        })
        .collect();

    // Extend the variants in `which` (indices into `tested`) to `target` draws.
    let extend = |states: &mut Vec<PermState>, which: &[usize], target: usize| {
        let target = target as u32;
        // Disjoint &mut access to the chosen states, one rayon task per variant.
        let mut picked: Vec<(usize, &mut PermState)> = Vec::with_capacity(which.len());
        let mut want = which.iter().copied().peekable();
        for (k, st) in states.iter_mut().enumerate() {
            if want.peek() == Some(&k) {
                picked.push((k, st));
                want.next();
            }
        }
        picked.into_par_iter().for_each_init(
            || (Vec::<u32>::new(), vec![0u64; words]),
            |(scratch, buf), (k, st)| {
                let i = tested[k];
                let row = &bits[i];
                let threshold = obs[k] - 1e-9;
                while st.draws < target && st.exceed < PERM_STOP_AFTER {
                    let n = PERM_BATCH.min(target - st.draws);
                    for _ in 0..n {
                        shuffle_bits(row, scratch, buf, &mut st.rng);
                        if sum_jaccard_bits(buf, &row.cov, &partners[k], &bits) >= threshold {
                            st.exceed += 1;
                        }
                    }
                    st.draws += n;
                }
            },
        );
    };
    let total = |states: &Vec<PermState>| states.iter().map(|s| s.draws as u64).sum::<u64>();

    let all: Vec<usize> = (0..m).collect();
    extend(&mut states, &all, min_rounds);
    let mut target = min_rounds;
    let k0 = states.iter().filter(|s| s.exceed == 0).count();
    println!(
        "Permutation stage 1: m={} k0={} R_target={} draws={} time={:.1}s",
        m, k0, target, total(&states), started.elapsed().as_secs_f64()
    );

    for pass in 0..PERM_MAX_STAGE2_PASSES {
        let floor: Vec<usize> = (0..m).filter(|&k| states[k].exceed == 0).collect();
        if floor.is_empty() {
            break;
        }
        let new_target = PERM_MAX_ROUNDS
            .min((PERM_HEADROOM * m as f64 / (alpha * floor.len() as f64)).ceil() as usize);
        if new_target <= target {
            break;
        }
        target = new_target;
        extend(&mut states, &floor, target);
        println!(
            "Permutation stage 2.{}: m={} k0={} R_target={} draws={} time={:.1}s",
            pass + 1, m, floor.len(), target, total(&states), started.elapsed().as_secs_f64()
        );
    }

    states.iter().map(|s| PermOutcome { exceed: s.exceed, draws: s.draws }).collect()
}

/// Whether `v` overlaps a known HP tract or starts in its padded window (D310 301-316, CA 512-526,
/// HVS-I 16181-16194).
fn indel_in_hp_tract(v: &Variant) -> bool {
    let name = generate_variant_name(v);
    let span = crate::scite::variant_spans(std::slice::from_ref(&name))[0];
    crate::tracts::overlaps_tract(&span) || matches!(span.start, 301..=316 | 512..=526 | 16181..=16194)
}

/// Opt-in PacBio promotion (`--indel-linked-min-hf`): an out-of-tract small indel with HF in
/// `[min_hf, indel_false_threshold)` is permutation-tested and, if it survives, written as PASS.
fn promoted_pb_indel(v: &Variant, hf: f64, data_type: &str, indel_false_threshold: f64, min_hf: Option<f64>) -> bool {
    let indel_len = (v.ref_allele.len() as i32 - v.alt_allele.len() as i32).abs();
    min_hf.is_some_and(|f| {
        data_type == "pacbio"
            && !is_snp_variant(v)
            && indel_len < 5
            && hf >= f
            && hf < indel_false_threshold
            && !indel_in_hp_tract(v)
    })
}

/// Co-occurrence permutation test: drops admitted variants whose BH q exceeds `p_value_threshold`.
fn permutation_test(
    matrix: &Array2<f64>,
    p_value_threshold: f64,
    heteroplasmic_error_threshold: f64,
    permutation_round: usize,
    filtered_var: &[Variant],
    coverage: &HashMap<usize, usize>,
    permutation_frequency_threshold: f64,
    data_type: &str,
    indel_false_threshold: f64,
    indel_linked_min_hf: Option<f64>,
) -> (Vec<Variant>, Array2<f64>) {
    // Admission: which variants are candidates for the permutation test at all.
    let admitted = |current_variant: &Variant| -> bool {
        // A variant whose position carries no coverage entry cannot be scored.
        let depth = coverage.get(&current_variant.pos).copied().unwrap_or(0);
        let frequency = if depth == 0 {
            0.0
        } else {
            current_variant.allele_count as f64 / depth as f64
        };

        if frequency > heteroplasmic_error_threshold {
            return false;
        }
        let indel_len = (current_variant.ref_allele.len() as i32 - current_variant.alt_allele.len() as i32).abs();
        // exclude large indel
        if indel_len > 50 {
            return false;
        }

        let is_snp = is_snp_variant(current_variant);

        // Denoised ONT SNVs remain partners for indels, but are not tested themselves.
        if data_type == "ont-denoised" && is_snp {
            return false;
        }

        // Jaccard co-occurrence penalizes variants on the majority lineage, so exempt high-HF, high-AC variants.
        if is_snp
            && current_variant.filter.is_none()
            && frequency >= COOC_EXEMPT_HF
            && current_variant.allele_count >= COOC_EXEMPT_MIN_AC
        {
            return false;
        }

        // PacBio: test SNPs only in the gray zone 3 ≤ AC < T(DP); AC ≥ T(DP) are exempt.
        if is_snp && data_type == "pacbio" {
            return current_variant.allele_count < pb_noise_threshold(depth);
        }
        // PacBio: a small indel below `indel_false_threshold` can never PASS, so it is tested only if promoted.
        if !is_snp && data_type == "pacbio" && indel_len < 5 && frequency < indel_false_threshold {
            return promoted_pb_indel(current_variant, frequency, data_type, indel_false_threshold, indel_linked_min_hf);
        }
        true
    };

    let names: Vec<String> = filtered_var.iter().map(generate_variant_name).collect();
    // No null for a variant above `permutation_frequency_threshold` by MATRIX alt frequency.
    let tested: Vec<usize> = (0..filtered_var.len())
        .filter(|&i| {
            admitted(&filtered_var[i])
                && alt_frequency(matrix.slice(s![i, ..])) <= permutation_frequency_threshold
        })
        .collect();
    let partners = partners_of(&tested, filtered_var, coverage, data_type);
    let outcomes = adaptive_permutation(matrix, &tested, &partners, &names, permutation_round, p_value_threshold);
    // A variant without draws is untested: missing evidence, not evidence of an artifact, so it skips BH.
    let (test_index, raw_p_values): (Vec<&str>, Vec<f64>) = tested
        .iter()
        .zip(&outcomes)
        .filter(|(_, o)| o.draws > 0)
        .map(|(&i, o)| (names[i].as_str(), o.p_value()))
        .unzip();
    let qvalues = adjust(&raw_p_values, Procedure::BenjaminiHochberg);
    let excluded: HashSet<&str> = test_index
        .into_iter()
        .zip(qvalues)
        .filter(|(_, q)| *q > p_value_threshold)
        .map(|(name, _)| name)
        .collect();

    let keep: Vec<usize> = (0..filtered_var.len()).filter(|&i| !excluded.contains(names[i].as_str())).collect();
    let kept = keep.iter().map(|&i| filtered_var[i].clone()).collect();
    (kept, matrix.select(Axis(0), &keep))
}

pub fn resolve_thresholds(
    data_type: &str,
    p_value_threshold: Option<f64>,
    frequency_threshold: Option<f64>,
    permutation_frequency_threshold: Option<f64>,
) -> (f64, f64, f64) {
    let (default_p, default_f, default_perm) = if data_type == "ont-r9" {
        (0.0001, 0.5, 0.7)
    } else {
        (0.01, 0.2, 0.7)
    };

    (
        p_value_threshold.unwrap_or(default_p),
        frequency_threshold.unwrap_or(default_f),
        permutation_frequency_threshold.unwrap_or(default_perm),
    )
}

pub fn resolve_indel_false_threshold(data_type: &str, explicit: Option<f64>) -> f64 {
    explicit.unwrap_or(if is_ont(data_type) { 0.15 } else { 0.1 })
}

/// Floor on heteroplasmic frequency for calling (`-v`). PacBio defaults to 0.002; others to 0.01.
pub fn resolve_vaf(data_type: &str, explicit: Option<f32>) -> f32 {
    explicit.unwrap_or(if data_type == "pacbio" { 0.002 } else { 0.01 })
}

fn snv_cutoff(platform: &str, explicit: Option<u8>) -> u8 {
    explicit.unwrap_or(if platform == "ont-denoised" { 20 } else { 0 })
}

/// Raw aligned bases for VCF frequencies only. Read genotyping still uses local alignment.
pub(crate) struct SnvCounts(Vec<[usize; 4]>);

impl SnvCounts {
    /// `None` when there is nothing to recount from: `contig` is not in the BAM, or no aligned
    /// base on it has a known quality. The caller then keeps its graph counts.
    fn from_bam(path: &Path, contig: &str, len: usize, cutoff: u8) -> anyhow::Result<Option<Self>> {
        let mut bam = BamReader::from_path(path)?;
        let Some(tid) = bam.header().tid(contig.as_bytes()) else {
            eprintln!(
                "Warning: SNV quality recount: contig {contig} not in {}; using graph frequencies.",
                path.display()
            );
            return Ok(None);
        };
        let mut counts = vec![[0; 4]; len];
        let mut known_quality = false;
        for record in bam.records() {
            let rec = record?;
            // Match mpileup -A -B -x: ignore unmapped, secondary, QC-failed and duplicate reads.
            if rec.tid() != tid as i32 || rec.flags() & 0x704 != 0 || rec.seq_len() == 0 {
                continue;
            }
            let seq = rec.seq();
            let qual = rec.qual();
            for [q, r] in rec.aligned_pairs() {
                let i = q as usize;
                if qual[i] == 255 {
                    continue;
                }
                known_quality = true;
                if qual[i] < cutoff {
                    continue;
                }
                if let Some(row) = counts.get_mut(r as usize) {
                    if let Some(b) = b"ACGT".iter().position(|&b| b == seq[i]) {
                        row[b] += 1;
                    }
                }
            }
        }
        if !known_quality {
            // Without this, every SNV would recount to zero and be dropped.
            eprintln!(
                "Warning: SNV quality recount: no base qualities on {contig} in {}; using graph frequencies.",
                path.display()
            );
            return Ok(None);
        }
        Ok(Some(Self(counts)))
    }

    fn counts(&self, v: &Variant) -> Option<(usize, usize)> {
        if v.variant_type != "SNP" || !is_snp_variant(v) {
            return None;
        }
        let row = self.0.get(v.pos)?;
        let idx = b"ACGT".iter().position(|&b| b == v.alt_allele.as_bytes()[0].to_ascii_uppercase())?;
        Some((row[idx], row.iter().sum()))
    }

    fn passes(&self, v: &Variant, min_hf: f32) -> bool {
        self.counts(v).map_or(true, |(ac, dp)| ac > 0 && ac as f32 / dp as f32 >= min_hf)
    }
}

/// The reads one calling pass is run on.
enum ReadSet<'a> {
    All,
    Without(&'a HashSet<String>),
    Only(&'a HashSet<String>),
}

impl ReadSet<'_> {
    fn has(&self, read: &str) -> bool {
        match self {
            ReadSet::All => true,
            ReadSet::Without(out) => !out.contains(read),
            ReadSet::Only(keep) => keep.contains(read),
        }
    }
}

/// Leave only `reads` on every edge, so the graph counts as if the others were never built in.
/// The reference path (`ref_name`) always stays: it is needed to spell the REF allele.
fn strip_reads(graph: &mut GraphicalGenome, reads: &ReadSet, ref_name: &str) {
    if matches!(reads, ReadSet::All) {
        return;
    }
    for edge in graph.edges.values_mut() {
        if let Some(list) = edge.get_mut("reads").and_then(|r| r.as_array_mut()) {
            list.retain(|r| r.as_str().map_or(true, |name| name == ref_name || reads.has(name)));
        }
    }
}

/// Copy the alignments of `reads` from `bam` to `out`; returns how many were kept.
fn write_bam_subset(bam: &Path, reads: &ReadSet, out: &Path) -> anyhow::Result<usize> {
    let mut reader = BamReader::from_path(bam)?;
    let header = rust_htslib::bam::Header::from_template(reader.header());
    let mut writer = rust_htslib::bam::Writer::from_path(out, &header, rust_htslib::bam::Format::Bam)?;
    let mut kept = 0;
    for record in reader.records() {
        let rec = record?;
        if !reads.has(std::str::from_utf8(rec.qname()).unwrap_or("")) {
            continue;
        }
        writer.write(&rec)?;
        kept += 1;
    }
    Ok(kept)
}

/// Everything a calling pass and its writers need besides the reads.
struct CallParams<'a> {
    graph_file: &'a PathBuf,
    sample_id: &'a str,
    ref_seq: &'a str,
    ref_header: &'a str,
    k: usize,
    minimal_ac: usize,
    hf_threshold: f32,
    data_type: &'a str,
    p_value_threshold: f64,
    heteroplasmic_frequency_threshold: f64,
    strand_bias_threshold: f64,
    snv_min_base_quality: Option<u8>,
    indel_false_threshold: f64,
    permutation_frequency_threshold: f64,
    permutation_rounds: usize,
    left_align: bool,
    linkage_rescue: bool,
    indel_linked_min_hf: Option<f64>,
}

/// The calls and matrices of one pass over a fixed set of reads.
struct CallPass {
    /// Graph calls after every filter, with their final allele counts.
    vars: Vec<Variant>,
    /// Graph depth by position.
    coverage: HashMap<usize, usize>,
    /// Linkage-rescued calls; `None` when rescue did not run.
    links: Option<RescuedCalls>,
    snv_counts: Option<SnvCounts>,
    indel_artifact_exempt: HashSet<String>,
    /// Graph-genotyped matrix before strand-bias and permutation filtering.
    raw: (Array2<f64>, Vec<Variant>, Vec<String>),
    /// Final read x variant matrix (BAM genotypes when there is a BAM).
    matrix: Array2<f64>,
    matrix_vars: Vec<Variant>,
    matrix_reads: Vec<String>,
}

impl CallPass {
    /// The depth a record of `v` is written with: the quality recount for an SNV, else the graph depth.
    fn depth(&self, v: &Variant) -> usize {
        self.snv_counts.as_ref().and_then(|c| c.counts(v)).map(|(_, dp)| dp)
            .unwrap_or_else(|| self.coverage.get(&v.pos).copied().unwrap_or(0))
    }
}

/// Rows of the final matrix whose VCF record is PASS. `labelled` are the variants written with
/// FILTER Second_haplotype (report mode only).
fn pass_rows(pass: &CallPass, indel_false_threshold: f64, labelled: &HashSet<String>) -> Vec<usize> {
    // A rescued call is written by `format_link_record`: no indel-artifact rule, no exemption.
    let rescued: HashSet<String> = pass.links.iter().flat_map(|l| &l.added)
        .map(|l| generate_variant_name(&link_variant(l)))
        .collect();
    (0..pass.matrix_vars.len())
        .filter(|&row| {
            let v = &pass.matrix_vars[row];
            let name = generate_variant_name(v);
            let (threshold, skip) = if rescued.contains(&name) {
                (0.0, false)
            } else {
                (indel_false_threshold, pass.indel_artifact_exempt.contains(&name))
            };
            record_filters(v, pass.depth(v), threshold, skip, labelled.contains(&name)).is_empty()
        })
        .collect()
}

/// One pass of graph calling, filtering and BAM genotyping over the reads in `subset`.
/// `bam` must already hold only those reads.
fn call_pass(p: &CallParams, bam: Option<&Path>, subset: &ReadSet) -> CallPass {
    // read in graphical genome
    let mut graph = agg::GraphicalGenome::load_graph(p.graph_file).unwrap();
    strip_reads(&mut graph, subset, p.ref_header);

    let (variants, graph_coverage, read_record, cover_record) =
        get_variant(
            &mut graph,
            p.k,
            p.ref_header,
            p.ref_seq.len(),
            if p.left_align { Some(p.ref_seq.as_bytes()) } else { None },
        );
    drop(graph);
    let candidates = collapse_identical_records(variants, p.ref_seq.len());
    let coverage = &graph_coverage;
    let filtered_var = filter_vcf_record(&candidates, coverage, p.minimal_ac, p.hf_threshold);
    let (matrix, var_record, read_set) =
        construct_matrix(&read_record, &cover_record, &filtered_var, true);

    // Strand-bias filtering runs before the permutation test so artifacts do not feed its null.
    let action = if p.data_type == "ont-denoised" { StrandBiasAction::Drop } else { StrandBiasAction::Flag };
    let (sb_filtered_var, sb_matrix) = match bam {
        Some(bam) => {
            let (strand_map, fwd_frac) = build_strand_map(bam);
            println!("Library forward-strand fraction: {:.3}", fwd_frac);
            println!("Strand-bias action: {:?} (SNPs below HF {:.3})", action, STRAND_BIAS_DROP_MAX_HF);
            let (sb_var, sb_matrix) = filter_strand_bias(
                &var_record,
                &matrix,
                &read_record,
                &strand_map,
                &cover_record,
                coverage,
                fwd_frac,
                p.strand_bias_threshold,
                p.permutation_frequency_threshold,
                action,
            );
            let sb_var = recount_flagged_indels_from_bam(
                &sb_var, bam, &strand_map, fwd_frac, p.ref_seq.as_bytes(), p.ref_header,
                p.strand_bias_threshold,
            );
            (sb_var, sb_matrix)
        }
        None => (var_record.clone(), matrix.clone()),
    };

    let (permu_filtered_var, filtered_matrix) = permutation_test(
        &sb_matrix,
        p.p_value_threshold,
        p.heteroplasmic_frequency_threshold,
        p.permutation_rounds,
        &sb_filtered_var,
        coverage,
        p.permutation_frequency_threshold,
        p.data_type,
        p.indel_false_threshold,
        p.indel_linked_min_hf,
    );

    // Only the filtered graph calls and potential linkage rescues need final genotypes.
    let evidence = bam.filter(|_| p.linkage_rescue).and_then(|path| {
        match linkage::rescue(path, p.ref_seq.as_bytes(), p.ref_header) {
            Ok((evidence, _)) => Some(evidence),
            Err(e) => {
                eprintln!("Warning: linkage rescue failed ({e:#}); continuing without it.");
                None
            }
        }
    });
    let cutoff = snv_cutoff(p.data_type, p.snv_min_base_quality);
    let snv_counts = if cutoff == 0 {
        None
    } else if let Some(path) = bam {
        SnvCounts::from_bam(path, p.ref_header, p.ref_seq.len(), cutoff)
            .unwrap_or_else(|e| { eprintln!("SNV recount failed: {e}"); std::process::exit(1) })
    } else {
        eprintln!("Warning: no BAM for SNV quality recount; using graph frequencies.");
        None
    };
    let mut genotypes = bam.map(|path| {
        let mut sites = permu_filtered_var.clone();
        if let Some(evidence) = &evidence {
            let mut names: HashSet<_> = sites.iter().map(generate_variant_name).collect();
            for candidate in evidence.candidates() {
                let variant = link_variant(candidate);
                if names.insert(generate_variant_name(&variant)) {
                    sites.push(variant);
                }
            }
        }
        let max_ed = if is_ont(p.data_type) { GENOTYPE_MAX_ED_ONT } else { u32::MAX };
        genotype_from_bam(path, p.ref_seq.as_bytes(), p.ref_header, &sites, max_ed, is_ont(p.data_type))
    });
    // Disallow a below-floor SNV as either endpoint, even if another partner survives.
    if let (Some(counts), Some(ev), Some((_, cover))) = (&snv_counts, &evidence, &mut genotypes) {
        for v in ev.candidates().iter().map(link_variant) {
            if !counts.passes(&v, p.hf_threshold) {
                cover.remove(&generate_variant_name(&v));
            }
        }
    }
    // Recheck links against exactly the calls used for the final matrix.
    let link_calls = evidence.as_ref().zip(genotypes.as_ref())
        .map(|(evidence, (reads, cover))| evidence.recheck(reads, cover));
    let (mut permu_filtered_var, mut new_links) = match &link_calls {
        Some(calls) => merge_link_calls(&permu_filtered_var, calls),
        None => (permu_filtered_var, RescuedCalls::default()),
    };
    if let Some(counts) = &snv_counts {
        permu_filtered_var.retain_mut(|v| {
            if let Some((ac, _)) = counts.counts(v) {
                v.allele_count = ac;
            }
            counts.passes(v, p.hf_threshold)
        });
        for link in &mut new_links.added {
            if let Some((ac, dp)) = counts.counts(&link_variant(link)) {
                link.ac = ac as u32;
                link.dp = dp as u32;
            }
        }
    }
    for l in &new_links.added {
        println!(
            "LINK m.{}{}>{} AC {} DP {} ({}/{}) partner {} shared {} enrich {:.1} log10p {:.2}",
            l.pos + 1, l.ref_allele, l.alt_allele, l.ac, l.dp, l.fwd, l.rev,
            l.partner_name, l.shared, l.enrich, l.log10p
        );
    }
    // Promoted PacBio indels that survived the test are PASS, not Potential_Artifact.
    let indel_artifact_exempt: HashSet<String> = permu_filtered_var
        .iter()
        .filter(|v| {
            let depth = coverage.get(&v.pos).copied().unwrap_or(0);
            let hf = if depth == 0 { 0.0 } else { v.allele_count as f64 / depth as f64 };
            promoted_pb_indel(v, hf, p.data_type, p.indel_false_threshold, p.indel_linked_min_hf)
        })
        .map(generate_variant_name)
        .collect();

    // Final read x variant matrix, from BAM genotypes when there is a BAM.
    let (final_matrix, final_vars, final_reads) = if let Some((reads, cover)) = &genotypes {
        let mut retained = permu_filtered_var.clone();
        retained.extend(new_links.added.iter().map(link_variant));
        let (matrix, variants, names) = construct_matrix(reads, cover, &retained, false);
        println!("Genotyped {} variants x {} reads from BAM", variants.len(), names.len());
        (matrix, variants, names)
    } else {
        (filtered_matrix, permu_filtered_var.clone(), read_set.clone())
    };

    let links = link_calls.is_some().then_some(new_links);
    CallPass {
        vars: permu_filtered_var,
        coverage: graph_coverage,
        links,
        snv_counts,
        indel_artifact_exempt,
        raw: (matrix, var_record, read_set),
        matrix: final_matrix,
        matrix_vars: final_vars,
        matrix_reads: final_reads,
    }
}

/// `call_pass` on a subset of the reads, which are first copied to the temporary BAM `tmp`.
fn call_subset(p: &CallParams, bam: Option<&Path>, subset: &ReadSet, tmp: &Path) -> CallPass {
    let Some(bam) = bam else { return call_pass(p, None, subset) };
    if let Err(e) = write_bam_subset(bam, subset, tmp) {
        eprintln!("Error writing {}: {e:#}", tmp.display());
        std::process::exit(1);
    }
    let pass = call_pass(p, Some(tmp), subset);
    let _ = std::fs::remove_file(tmp);
    pass
}

/// Write the calls of one haplotype: the VCF `out` and `.matrix.csv` (its PASS records); for the
/// sample's own haplotype (`own`) also `.evidence_matrix.csv` (every record) and `.raw_matrix.csv`.
fn write_calls(
    p: &CallParams,
    pass: &CallPass,
    out: &PathBuf,
    labels: Option<&HashSet<String>>,
    header: &[String],
    own: bool,
) {
    let _ = write_vcf(
        &pass.vars,
        &pass.coverage,
        out,
        p.sample_id,
        p.ref_header,
        p.ref_seq.len(),
        p.indel_false_threshold,
        p.left_align,
        pass.links.as_ref(),
        pass.snv_counts.as_ref(),
        &pass.indel_artifact_exempt,
        labels,
        header,
    );
    if own {
        let _ = write_matrix_to_csv(&pass.raw.0, &pass.raw.1, &pass.raw.2, out.with_extension("raw_matrix.csv"));
    }
    // matrix.csv: the PASS records of this VCF. evidence_matrix.csv: every record of it.
    let none = HashSet::new();
    let rows = pass_rows(pass, p.indel_false_threshold, labels.unwrap_or(&none));
    let pass_vars: Vec<Variant> = rows.iter().map(|&r| pass.matrix_vars[r].clone()).collect();
    if let Err(e) = write_matrix_to_csv(&pass.matrix.select(Axis(0), &rows), &pass_vars, &pass.matrix_reads, out.with_extension("matrix.csv")) {
        eprintln!("Error writing matrix: {e}");
    }
    if own {
        if let Err(e) = write_matrix_to_csv(&pass.matrix, &pass.matrix_vars, &pass.matrix_reads, out.with_extension("evidence_matrix.csv")) {
            eprintln!("Error writing evidence matrix: {e}");
        }
    }
}

pub fn start(
    graph_file: &PathBuf,
    fasta_reference: &PathBuf,
    k: usize,
    minimal_ac: usize,
    output_file: &PathBuf,
    sample_id: &str,
    hf_threshold: f32,
    data_type: &str,
    p_value_threshold: f64,
    heteroplasmic_frequency_threshold: f64,
    // Raw (pre-denoise) BAM of the same reads: strand map, linkage rescue and the matrix.
    bam: Option<&Path>,
    strand_bias_threshold: f64,
    snv_min_base_quality: Option<u8>,
    indel_false_threshold: f64,
    permutation_frequency_threshold: f64,
    permutation_rounds: usize,
    left_align: bool,
    linkage_rescue: bool,
    indel_linked_min_hf: Option<f64>,
    // Detect reads of a second mtDNA haplotype and label their variants `Second_haplotype`.
    flag_second_haplotype: bool,
    // With the detection on: keep those reads and variants in the final read x variant matrix.
    report_second_haplotype: bool,
) {
    // reference fasta information
    let ref_reader = Reader::from_file(fasta_reference).unwrap();
    let reference_sequence: Vec<Record> = ref_reader.records().map(|r| r.unwrap()).collect();
    let ref_seq = String::from_utf8_lossy(reference_sequence[0].seq()).to_string();
    let ref_header = reference_sequence[0].id().to_string();

    let params = CallParams {
        graph_file,
        sample_id,
        ref_seq: &ref_seq,
        ref_header: &ref_header,
        k,
        minimal_ac,
        hf_threshold,
        data_type,
        p_value_threshold,
        heteroplasmic_frequency_threshold,
        strand_bias_threshold,
        snv_min_base_quality,
        indel_false_threshold,
        permutation_frequency_threshold,
        permutation_rounds,
        left_align,
        linkage_rescue,
        indel_linked_min_hf,
    };
    let first = call_pass(&params, bam, &ReadSet::All);

    // Reads that are not the sample's own mtDNA (contamination, mixture, stray NUMT reads).
    let second = if flag_second_haplotype {
        detect_second_haplotype(&first.matrix, &first.matrix_vars, &first.matrix_reads, &ref_header)
    } else {
        SecondHaplotype::default()
    };
    let foreign = second.excluded();
    let total = first.matrix_reads.len();
    if flag_second_haplotype {
        println!(
            "Second haplotype: {} of {} reads in {} foreign haplotype(s), {} other foreign read(s)",
            second.reads.len(), total, second.n_foreign(), second.unclustered.len(),
        );
        if second.n_foreign() == SECOND_HAP_MAX_ROUNDS {
            eprintln!("Warning: {SECOND_HAP_MAX_ROUNDS} foreign haplotypes found, the limit; the remaining reads may still be mixed.");
        }
        if foreign.len() as f64 >= SECOND_HAP_AMBIGUOUS_FRAC * total.max(1) as f64 {
            eprintln!(
                "Warning: {:.1}% of the reads are foreign; which haplotype is the sample's own is not reliable.",
                100.0 * foreign.len() as f64 / total.max(1) as f64
            );
        }
        if let Err(e) = std::fs::write(
            output_file.with_extension("read_assignment.tsv"),
            read_assignment_tsv(&first.matrix_reads, &second),
        ) {
            eprintln!("Error writing read assignment: {e}");
        }
    }

    // One haplotype, or report mode: the first pass is the result.
    if foreign.is_empty() || report_second_haplotype {
        let labels = flag_second_haplotype.then_some(&second.variants);
        write_calls(&params, &first, output_file, labels, &[], true);
        return;
    }

    // Haplotype 1 is the sample's own; 2.. are the foreign ones. Each is called once, on its own reads.
    let haplotypes = second.n_foreign() + 1;
    let tmp = output_file.with_extension("subset.tmp.bam");
    for hap in 1..=haplotypes {
        let members: HashSet<String> = second.haplotype_of.iter()
            .filter(|(_, h)| **h == hap)
            .map(|(read, _)| read.clone())
            .collect();
        let (subset, out, n_reads) = if hap == 1 {
            (ReadSet::Without(&foreign), output_file.clone(), total - foreign.len())
        } else {
            (ReadSet::Only(&members), output_file.with_extension(format!("hap{hap}.vcf")), members.len())
        };
        println!("Haplotype {hap} of {haplotypes}: calling on {n_reads} reads");
        let pass = call_subset(&params, bam, &subset, &tmp);
        let header = [format!("##HimitoHaplotype=index={hap};of={haplotypes};reads={n_reads};total={total}")];
        write_calls(&params, &pass, &out, None, &header, hap == 1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::rngs::StdRng;
    use rand::{Rng, SeedableRng};
    use serde_json::json;

    /// A graph from named anchors and edges (each edge JSON carries `src`/`dst`); adjacency follows the edges.
    fn graph(anchors: &[(&str, serde_json::Value)], edges: &[(&str, serde_json::Value)]) -> GraphicalGenome {
        let mut g = GraphicalGenome {
            anchor: anchors.iter().map(|(n, a)| (n.to_string(), a.clone())).collect(),
            edges: HashMap::new(),
            outgoing: HashMap::new(),
            incoming: HashMap::new(),
        };
        for (name, e) in edges {
            let src = e["src"][0].as_str().unwrap().to_string();
            let dst = e["dst"][0].as_str().unwrap().to_string();
            g.outgoing.entry(src.clone()).or_default().push(name.to_string());
            g.incoming.entry(dst.clone()).or_default().push(name.to_string());
            g.incoming.insert(name.to_string(), vec![src]);
            g.outgoing.insert(name.to_string(), vec![dst]);
            g.edges.insert(name.to_string(), e.clone());
        }
        g
    }

    fn sorted(reads: HashSet<String>) -> Vec<String> {
        let mut v: Vec<String> = reads.into_iter().collect();
        v.sort();
        v
    }

    /// Typed the way `get_variants_from_cigar` types it: equal lengths SNP, longer REF DEL, else INS.
    fn var(pos: usize, ref_allele: &str, alt: &str, allele_count: usize) -> Variant {
        let variant_type = match ref_allele.len().cmp(&alt.len()) {
            std::cmp::Ordering::Equal => "SNP",
            std::cmp::Ordering::Greater => "DEL",
            std::cmp::Ordering::Less => "INS",
        };
        Variant {
            pos,
            ref_allele: ref_allele.to_string(),
            alt_allele: alt.to_string(),
            variant_type: variant_type.to_string(),
            allele_count,
            filter: None,
        }
    }

    fn snp(pos: usize, alt: &str, allele_count: usize) -> Variant {
        var(pos, "T", alt, allele_count)
    }

    #[test]
    fn record_variant_reads_uses_raw_position_for_wraparound_bubble() {
        // Bubbles [0, 5) and [8, 12): in raw coordinates the second crosses the origin of a 10 bp reference.
        let g = graph(
            &[("A1", json!({"pos": 0})), ("A2", json!({"pos": 5})), ("A3", json!({"pos": 8})), ("A4", json!({"pos": 12}))],
            &[
                ("E1", json!({"src": ["A1"], "dst": ["A2"], "reads": ["r1", "r2"], "variants": "5="})),
                ("E2", json!({"src": ["A1"], "dst": ["A2"], "reads": ["r3"], "variants": "2=1X2="})),
                ("E3", json!({"src": ["A3"], "dst": ["A4"], "reads": ["r4"], "variants": "4="})),
                ("E4", json!({"src": ["A3"], "dst": ["A4"], "reads": ["r5"], "variants": "1=1X2="})),
            ],
        );
        let dict = get_graph_intervals(&g, 10);
        // Raw position 11 wraps to 1, which lies in the other bubble.
        let raw = vec![snp(11, "G", 1)];
        let wrapped = circuliarize_variants(raw.clone(), 10);
        assert_eq!(wrapped[0].pos, 1);

        let (mut read_record, mut cover_record) = (HashMap::new(), HashMap::new());
        record_variant_reads(&raw, &wrapped, &dict, &g, &[json!("r4"), json!("r5")], &mut read_record, &mut cover_record);
        assert_eq!(sorted(cover_record[&generate_variant_name(&wrapped[0])].clone()), ["r4", "r5"]);
    }

    #[test]
    fn bubble_cover_reads_excludes_edges_with_no_computed_variant() {
        // r3 crosses the bubble only via E_private, which has no CIGAR and so was never genotyped.
        let g = graph(
            &[("A1", json!({"pos": 0})), ("A2", json!({"pos": 10}))],
            &[
                ("E_real", json!({"src": ["A1"], "dst": ["A2"], "reads": ["r1", "r2"], "variants": "5=1X4="})),
                ("E_private", json!({"src": ["A1"], "dst": ["A2"], "reads": ["r3"]})),
            ],
        );
        let dict = get_graph_intervals(&g, 10);
        assert_eq!(sorted(bubble_cover_reads(&dict, 5, &g)), ["r1", "r2"]);
    }

    #[test]
    fn origin_spanning_bubble_covers_its_reads_on_both_sides_of_the_origin() {
        // E_wrap closes the circle: 8 -> 10 (== ref_length) -> 2.
        let g = graph(
            &[("A_first", json!({"pos": 2})), ("A_mid", json!({"pos": 5})), ("A_last", json!({"pos": 8}))],
            &[
                ("E_mid", json!({"src": ["A_first"], "dst": ["A_mid"], "reads": ["r1"], "variants": "3="})),
                ("E_wrap", json!({"src": ["A_last"], "dst": ["A_first"], "reads": ["rw1", "rw2"], "variants": "2=1X1="})),
            ],
        );
        let dict = get_graph_intervals(&g, 10);
        for raw_pos in [8, 10] {
            assert_eq!(sorted(bubble_cover_reads(&dict, raw_pos, &g)), ["rw1", "rw2"], "raw pos {raw_pos}");
        }
        assert_eq!(sorted(bubble_cover_reads(&dict, 3, &g)), ["r1"]);
    }

    #[test]
    fn source_and_sink_edges_get_no_interval() {
        // SOURCE/SINK have no anchor coordinate.
        let g = graph(
            &[("A1", json!({"pos": 900})), ("A2", json!({"pos": 910}))],
            &[
                ("E_real", json!({"src": ["A1"], "dst": ["A2"], "reads": ["r1"], "variants": "5=1X4="})),
                ("E_source", json!({"src": ["SOURCE"], "dst": ["A2"], "reads": ["rs"], "variants": "5="})),
                ("E_sink", json!({"src": ["A1"], "dst": ["SINK"], "reads": ["rk"], "variants": "5="})),
            ],
        );
        let dict = get_graph_intervals(&g, 16569);
        assert_eq!(dict.len(), 1);
        assert!(bubble_cover_reads(&dict, 42, &g).is_empty());
        assert_eq!(sorted(bubble_cover_reads(&dict, 905, &g)), ["r1"]);
    }

    // ---- permutation test ----

    #[test]
    fn permutation_test_platform_exemptions() {
        // A SNP and an indel carried by the same 3 of 30 reads, and a SNP scattered over 3 other reads.
        let variants = vec![snp(100, "A", 3), var(200, "TT", "T", 3), snp(300, "G", 3)];
        let mut matrix = Array2::<f64>::zeros((3, 30));
        matrix.slice_mut(s![0..2, 0..3]).fill(1.0);
        for j in [10, 17, 24] {
            matrix[[2, j]] = 1.0;
        }
        let coverage: HashMap<usize, usize> = variants.iter().map(|v| (v.pos, 30)).collect();
        let artifact = generate_variant_name(&variants[2]);
        // Denoised ONT exempts SNPs but raw ONT does not.
        for (data_type, artifact_kept) in [("ont-denoised", true), ("ont-r10", false), ("ont-r9", false), ("pacbio", true)] {
            let (kept, _) = permutation_test(&matrix, 0.5, 0.9, 200, &variants, &coverage, 0.9, data_type, resolve_indel_false_threshold(data_type, None), None);
            let names: Vec<String> = kept.iter().map(generate_variant_name).collect();
            assert_eq!(names.contains(&artifact), artifact_kept, "{data_type}");
            assert_eq!(names.len(), 2 + artifact_kept as usize, "{data_type}: the lineage pair survives");
        }
    }

    #[test]
    fn denoised_ont_still_tests_indels_against_exempt_snvs() {
        let variants = vec![snp(100, "A", 3), var(200, "TT", "T", 3)];
        let coverage = [(100, 30), (200, 30)].into_iter().collect();
        let mut matrix = Array2::<f64>::zeros((2, 30));
        matrix.slice_mut(s![0, 0..3]).fill(1.0);
        matrix.slice_mut(s![1, 10..13]).fill(1.0);
        let (kept, _) = permutation_test(
            &matrix, 0.01, 0.2, 200, &variants, &coverage, 0.7, "ont-denoised", 0.15, None,
        );
        assert_eq!(kept.len(), 1);
        assert_eq!(kept[0].pos, 100);
    }

    #[test]
    fn permutation_test_keeps_variants_it_cannot_test() {
        // Alt in 9 of 10 matrix reads: above the 0.7 permutation frequency threshold, so no null is drawn,
        // although allele_count / depth = 0.02 admits both variants.
        let variants = vec![snp(100, "A", 2), snp(200, "C", 2)];
        let mut matrix = Array2::<f64>::zeros((2, 10));
        matrix.slice_mut(s![.., ..9]).fill(1.0);
        let coverage: HashMap<usize, usize> = [(100, 100), (200, 100)].into_iter().collect();
        let (kept, _) = permutation_test(&matrix, 0.5, 0.5, 16, &variants, &coverage, 0.7, "ont-r10", 0.015, None);
        assert_eq!(kept.len(), 2, "an untested variant must be kept, not dropped");
    }

    /// X sits on 45 random reads of the majority lineage A (reads 0..240), next to minor lineages B and C.
    fn run_majority_lineage(x: Variant) -> Vec<String> {
        let n_reads = 300;
        let lineages = [(0usize, 240usize, 3usize), (240, 276, 15), (276, 300, 15)];
        let n_markers: usize = lineages.iter().map(|l| l.2).sum();
        let mut matrix = Array2::<f64>::zeros((1 + n_markers, n_reads));
        let mut rng = StdRng::seed_from_u64(12969);
        let mut placed = 0;
        while placed < 45 {
            let j = rng.random_range(0..240);
            if matrix[[0, j]] == 0.0 {
                matrix[[0, j]] = 1.0;
                placed += 1;
            }
        }
        let mut variants = vec![x];
        for (lo, hi, n) in lineages {
            for _ in 0..n {
                matrix.slice_mut(s![variants.len(), lo..hi]).fill(1.0);
                variants.push(snp(1000 + 10 * (variants.len() - 1), "G", hi - lo));
            }
        }
        let coverage: HashMap<usize, usize> = variants.iter().map(|v| (v.pos, n_reads)).collect();
        let (kept, _) = permutation_test(&matrix, 0.01, 0.2, 1000, &variants, &coverage, 0.7, "ont-r10", 0.015, None);
        // A untested, B/C tested: all lineage markers survive.
        assert_eq!(kept.iter().filter(|v| v.pos >= 1000).count(), n_markers, "lineage markers must survive");
        kept.iter().map(generate_variant_name).collect()
    }

    #[test]
    fn cooccurrence_test_exempts_strong_balanced_snps() {
        // The co-occurrence statistic punishes a variant that sits on the MAJORITY lineage.
        let x = snp(500, "C", 45);
        let name = generate_variant_name(&x);
        assert!(
            run_majority_lineage(x.clone()).contains(&name),
            "a strong strand-balanced SNP must be exempt from the co-occurrence veto"
        );
        let biased = Variant { filter: Some("Strand_bias".into()), ..x };
        assert!(!run_majority_lineage(biased).contains(&name), "a strand-biased SNP must still be tested and rejected");
        let indel = var(500, "TT", "T", 45);
        let name = generate_variant_name(&indel);
        assert!(!run_majority_lineage(indel).contains(&name), "an indel with the same evidence must still be tested");
    }

    /// `n` random genotype cells: ~20% NaN (uncovered), ~10% alt.
    fn random_genotype_row(rng: &mut StdRng, n: usize) -> Vec<f64> {
        (0..n)
            .map(|_| match rng.random::<f64>() {
                u if u < 0.20 => f64::NAN,
                u if u < 0.30 => 1.0,
                _ => 0.0,
            })
            .collect()
    }

    #[test]
    fn bit_jaccard_matches_f64_jaccard() {
        // Reference: alt = > 0.5, reads uncovered in either row skipped.
        let jaccard_f64 = |a: &[f64], b: &[f64]| {
            let (mut inter, mut union) = (0, 0);
            for (x, y) in a.iter().zip(b).filter(|(x, y)| !x.is_nan() && !y.is_nan()) {
                inter += (*x > 0.5 && *y > 0.5) as u32;
                union += (*x > 0.5 || *y > 0.5) as u32;
            }
            if union == 0 { 0.0 } else { inter as f64 / union as f64 }
        };
        let mut rng = StdRng::seed_from_u64(7);
        for _ in 0..200 {
            let a = random_genotype_row(&mut rng, 300);
            let b = random_genotype_row(&mut rng, 300);
            let (ba, bb) = (BitRow::from_row(&a), BitRow::from_row(&b));
            assert_eq!(jaccard_bits(&ba.alt, &ba.cov, &bb), jaccard_f64(&a, &b));
        }
    }

    #[test]
    fn bit_shuffle_preserves_alt_count_and_coverage() {
        let mut rng = StdRng::seed_from_u64(11);
        let br = BitRow::from_row(&random_genotype_row(&mut rng, 300));
        let mut scratch: Vec<u32> = Vec::new();
        let mut alt = vec![0u64; br.alt.len()];
        for _ in 0..1000 {
            shuffle_bits(&br, &mut scratch, &mut alt, &mut rng);
            assert_eq!(alt.iter().map(|x| x.count_ones()).sum::<u32>(), br.n_alt, "shuffle must preserve the alt count");
            assert!(alt.iter().zip(&br.cov).all(|(a, c)| a & !c == 0), "shuffled alts must stay inside the covered reads");
        }
    }

    #[test]
    fn adaptive_permutation_resolves_the_bh_floor() {
        // 10 identical lineage rows (alt in the same 24 of 400 reads) plus 120 independent 8-read noise rows.
        let n_reads = 400;
        let mut rng = StdRng::seed_from_u64(2026);
        let mut variants = Vec::new();
        let mut matrix = Array2::<f64>::zeros((130, n_reads));
        for i in 0..130 {
            variants.push(snp(100 + i, "A", if i < 10 { 24 } else { 8 }));
            if i < 10 {
                matrix.slice_mut(s![i, ..24]).fill(1.0);
            } else {
                let mut placed = 0;
                while placed < 8 {
                    let j = rng.random_range(0..n_reads);
                    if matrix[[i, j]] == 0.0 {
                        matrix[[i, j]] = 1.0;
                        placed += 1;
                    }
                }
            }
        }
        let coverage: HashMap<usize, usize> = variants.iter().map(|v| (v.pos, n_reads)).collect();

        // 1000 rounds alone put the lineage rows at p = 1/1001, BH q = 0.013 > 0.01: stage 2 must lift that floor.
        let (kept, _) = permutation_test(&matrix, 0.01, 0.2, 1000, &variants, &coverage, 0.7, "ont-r10", 0.015, None);
        let lineage = kept.iter().filter(|v| v.pos < 110).count();
        assert_eq!(lineage, 10, "every lineage row must be kept");
        assert!(kept.len() - lineage <= 1, "at most one noise row may survive, got {}", kept.len() - lineage);

        let tested: Vec<usize> = (0..130).collect();
        let names: Vec<String> = variants.iter().map(generate_variant_name).collect();
        let partners = partners_of(&tested, &variants, &coverage, "ont-r10");
        let outcomes = adaptive_permutation(&matrix, &tested, &partners, &names, 1000, 0.01);
        let needed = (PERM_HEADROOM * 130.0 / (0.01 * 10.0)).ceil() as u32;
        let max_draws = outcomes.iter().map(|o| o.draws).max().unwrap();
        assert!(max_draws >= needed, "{needed} rounds needed, drew at most {max_draws}");
        // Clear nulls stop early.
        let clear: Vec<&PermOutcome> = outcomes.iter().filter(|o| o.p_value() > 0.1).collect();
        assert!(clear.len() > 50, "expected many clear nulls, saw {}", clear.len());
        assert!(clear.iter().all(|o| o.draws < 1000), "clear nulls must stop before 1000 draws");
        // Per-variant seeds make the outcome independent of thread scheduling.
        assert_eq!(adaptive_permutation(&matrix, &tested, &partners, &names, 1000, 0.01), outcomes);
    }

    // ---- PacBio permutation rules ----

    /// One matrix row per entry of `alt_reads` (the reads carrying that row's alt) over `n_reads` reads.
    fn alt_matrix(n_reads: usize, alt_reads: &[Vec<usize>]) -> Array2<f64> {
        let mut m = Array2::<f64>::zeros((alt_reads.len(), n_reads));
        for (i, reads) in alt_reads.iter().enumerate() {
            for &j in reads {
                m[[i, j]] = 1.0;
            }
        }
        m
    }

    /// Positions the PacBio permutation test keeps at uniform `depth` (p 0.01, f 0.2, indel false threshold 0.1).
    fn pb_kept(variants: &[Variant], alt_reads: &[Vec<usize>], n_reads: usize, depth: usize, min_hf: Option<f64>) -> Vec<usize> {
        let coverage: HashMap<usize, usize> = variants.iter().map(|v| (v.pos, depth)).collect();
        let matrix = alt_matrix(n_reads, alt_reads);
        let (kept, _) = permutation_test(&matrix, 0.01, 0.2, 500, variants, &coverage, 0.7, "pacbio", 0.1, min_hf);
        kept.iter().map(|v| v.pos).collect()
    }

    #[test]
    fn pb_noise_threshold_matches_poisson_table() {
        for (dp, t) in [(0, 3), (6, 3), (88, 3), (268, 5), (970, 8), (6494, 25)] {
            assert_eq!(pb_noise_threshold(dp), t, "DP {dp}");
        }
    }

    #[test]
    fn presets_by_data_type() {
        for dt in ["ont-r9", "ont-r10", "ont-denoised"] {
            let want = if dt == "ont-r9" { (0.0001, 0.5, 0.7) } else { (0.01, 0.2, 0.7) };
            assert_eq!(resolve_thresholds(dt, None, None, None), want, "{dt}");
            assert_eq!(resolve_vaf(dt, None), 0.01, "{dt}");
        }
        assert_eq!(resolve_vaf("pacbio", None), 0.002);
        // An explicit value wins, 0 included.
        assert_eq!(resolve_vaf("pacbio", Some(0.05)), 0.05);
        assert_eq!(resolve_vaf("ont-r10", Some(0.0)), 0.0);
    }

    #[test]
    fn pacbio_snps_are_tested_only_in_gray_zone() {
        // DP 6500, T = 25: the AC-20 SNPs are tested, the AC-30 backbone (the only partner) is exempt.
        // The two AC-20 SNPs on the backbone's reads survive; the scattered one is dropped.
        let variants = [snp(1000, "A", 20), snp(3000, "A", 20), snp(5000, "C", 30), snp(7000, "G", 20)];
        let reads = [(0..20).collect(), (0..20).collect(), (0..30).collect(), (50..70).collect()];
        assert_eq!(pb_kept(&variants, &reads, 200, 6500, None), vec![1000, 3000, 5000]);
        // DP 90, T = 3: every SNP with AC >= 3 is exempt, linked or not.
        let variants = [snp(100, "A", 3), snp(200, "C", 5)];
        assert_eq!(pb_kept(&variants, &[vec![10, 17, 24], (0..5).collect()], 30, 90, None).len(), 2);
    }

    #[test]
    fn pacbio_small_indel_is_tested_only_above_the_false_threshold_or_when_promoted() {
        // HF 0.05 < 0.1: never PASS, so untested and kept; HF 0.12: tested and, with no partner, dropped.
        let variants = [var(1000, "TT", "T", 50), var(3000, "TT", "T", 120)];
        assert_eq!(pb_kept(&variants, &[(0..50).collect(), (60..180).collect()], 200, 1000, None), vec![1000]);

        // Promotion (min HF 0.01) tests an out-of-tract 3% indel: linked to the backbone it stays ...
        let backbone = snp(5000, "G", 30);
        let outside = var(247, "GA", "G", 30);
        let inside = var(16182, "A", "ACC", 20);
        assert!(!indel_in_hp_tract(&outside) && indel_in_hp_tract(&inside));
        let variants = [outside, inside, backbone.clone()];
        let reads = [(0..30).collect(), (100..120).collect(), (0..60).collect()];
        // ... and the in-tract 2% indel is not promoted, so it stays untested.
        assert_eq!(pb_kept(&variants, &reads, 200, 1000, Some(0.01)), vec![247, 16182, 5000]);
        // ... while an unlinked promoted indel is dropped.
        let variants = [var(900, "GA", "G", 30), backbone];
        assert_eq!(pb_kept(&variants, &[(100..130).collect(), (0..30).collect()], 200, 1000, Some(0.01)), vec![5000]);
    }

    #[test]
    fn pacbio_partners_exclude_adjacent_and_subthreshold_rows() {
        // An adjacent pair on the same reads has no partner >= PB_PARTNER_MIN_DIST away: both dropped.
        let variants = [snp(100, "A", 5), snp(101, "C", 5), snp(5000, "G", 30)];
        assert_eq!(pb_kept(&variants, &[(0..5).collect(), (0..5).collect(), (20..50).collect()], 100, 6500, None), vec![5000]);
        // Gray-zone rows sharing reads only with each other have no partner at all: all dropped.
        let variants = [snp(1000, "A", 6), snp(3000, "C", 6), snp(5000, "G", 6)];
        assert!(pb_kept(&variants, &[(0..6).collect(), (0..6).collect(), (0..6).collect()], 100, 6500, None).is_empty());
    }

    #[test]
    fn ont_permutation_outcomes_are_pinned() {
        // Lineage A (AC 20), lineage B (AC 6), an adjacent error pair, a scattered SNP, a 1 bp deletion and an
        // AC-30 SNP on reads no other row uses, all at depth 6500. The scattered and AC-30 SNPs look like the
        // null (p ~ 1) and are rejected on raw ONT only. Every other row sits at the p floor.
        let variants = vec![
            snp(1000, "A", 20), snp(3000, "A", 20), snp(5000, "A", 20), snp(7000, "C", 6), snp(9000, "C", 6),
            snp(11000, "G", 3), snp(11001, "G", 3), snp(13000, "A", 3), var(15000, "TT", "T", 10), snp(17000, "C", 30),
        ];
        let reads: Vec<Vec<usize>> = vec![
            (0..20).collect(), (0..20).collect(), (0..20).collect(), (20..26).collect(), (20..26).collect(),
            (30..33).collect(), (30..33).collect(), vec![40, 90, 150], (0..10).collect(), (100..130).collect(),
        ];
        let matrix = alt_matrix(200, &reads);
        let coverage: HashMap<usize, usize> = variants.iter().map(|v| (v.pos, 6500)).collect();
        let names: Vec<String> = variants.iter().map(generate_variant_name).collect();
        let tested: Vec<usize> = (0..variants.len()).collect();
        let mut want_outcomes = vec![(0, 1000); 10];
        want_outcomes[7] = (100, 100);
        want_outcomes[9] = (100, 100);
        for dt in ["ont-r9", "ont-r10", "ont-denoised"] {
            let (kept, _) = permutation_test(&matrix, 0.01, 0.2, 1000, &variants, &coverage, 0.7, dt, 0.015, None);
            let kept: Vec<usize> = kept.iter().map(|v| v.pos).collect();
            if dt == "ont-denoised" {
                assert_eq!(kept, variants.iter().map(|v| v.pos).collect::<Vec<_>>());
            } else {
                assert_eq!(kept, vec![1000, 3000, 5000, 7000, 9000, 11000, 11001, 15000], "{dt}");
            }
            let partners = partners_of(&tested, &variants, &coverage, dt);
            let outcomes = adaptive_permutation(&matrix, &tested, &partners, &names, 1000, 0.01);
            let got: Vec<(u32, u32)> = outcomes.iter().map(|o| (o.exceed, o.draws)).collect();
            assert_eq!(got, want_outcomes, "{dt}");
        }
    }

    // ---- strand bias ----

    /// One variant's strand evidence: alt reads per strand, plus further covering reads per strand.
    struct SbCase {
        variants: Vec<Variant>,
        matrix: Array2<f64>,
        read_record: HashMap<String, Vec<serde_json::Value>>,
        strand_map: HashMap<String, bool>,
        cover_record: HashMap<String, HashSet<String>>,
        coverage: HashMap<usize, usize>,
    }

    fn sb_case(variant: Variant, alt_fwd: usize, alt_rev: usize, cover_fwd: usize, cover_rev: usize, depth: usize) -> SbCase {
        let name = generate_variant_name(&variant);
        let (mut strand_map, mut alt, mut cover) = (HashMap::new(), Vec::new(), HashSet::new());
        for (prefix, n, is_rev, is_alt) in
            [("af", alt_fwd, false, true), ("ar", alt_rev, true, true), ("cf", cover_fwd, false, false), ("cr", cover_rev, true, false)]
        {
            for i in 0..n {
                let read = format!("{prefix}{i}");
                strand_map.insert(read.clone(), is_rev);
                if is_alt {
                    alt.push(json!(read));
                }
                // As in `get_variant`, the cover set includes the alt reads.
                cover.insert(read);
            }
        }
        SbCase {
            matrix: Array2::zeros((1, 1)),
            read_record: [(name.clone(), alt)].into_iter().collect(),
            cover_record: [(name, cover)].into_iter().collect(),
            coverage: [(variant.pos, depth)].into_iter().collect(),
            variants: vec![variant],
            strand_map,
        }
    }

    fn run_sb(case: &SbCase, library_frac: f64, action: StrandBiasAction) -> (Vec<Variant>, Array2<f64>) {
        filter_strand_bias(
            &case.variants, &case.matrix, &case.read_record, &case.strand_map, &case.cover_record,
            &case.coverage,
            library_frac, 0.01, 0.7, action,
        )
    }

    #[test]
    fn strand_bias_drop_removes_only_low_hf_snps() {
        // 10 forward-only alt reads against a balanced library.
        let flagged = |kept: &[Variant]| kept.len() == 1 && kept[0].filter.as_deref() == Some("Strand_bias");
        let low = sb_case(snp(100, "A", 10), 10, 0, 0, 0, 200); // HF 0.05
        assert!(flagged(&run_sb(&low, 0.5, StrandBiasAction::Flag).0));
        let (kept, kept_matrix) = run_sb(&low, 0.5, StrandBiasAction::Drop);
        assert!(kept.is_empty() && kept_matrix.nrows() == 0, "dropped together with its matrix row");
        // At HF 0.20 (above STRAND_BIAS_DROP_MAX_HF), or as an indel: flagged, never dropped.
        let high = sb_case(snp(100, "A", 10), 10, 0, 0, 0, 50);
        assert!(flagged(&run_sb(&high, 0.5, StrandBiasAction::Drop).0));
        let indel = sb_case(var(100, "TT", "T", 10), 10, 0, 0, 0, 200);
        assert!(flagged(&run_sb(&indel, 0.5, StrandBiasAction::Drop).0));
    }

    #[test]
    fn strand_bias_tests_against_the_site_local_null() {
        assert!(strand_bias_pvalue(600, 400, 0.5) < 0.01);
        // (case, library forward fraction, flagged)
        let cases = [
            // 7805G>A: alt 45F/27R is skewed against the library but not against its 54%-forward site.
            (sb_case(snp(7805, "A", 72), 45, 27, 54, 46, 1000), 0.498, false),
            // 600F/400R is significant, but its 0.10 effect is below STRAND_BIAS_MIN_EFFECT.
            (sb_case(snp(500, "A", 1000), 600, 400, 50, 50, 5000), 0.5, false),
            // 33CG>C: the 34 reverse-only alt reads are left out of the null, or they would hide their own skew.
            (sb_case(var(33, "CG", "C", 34), 0, 34, 2, 2, 302), 0.498, true),
            // Only 10 covering reads without the alt: too few for a local null, so the library fraction is used.
            (sb_case(snp(100, "A", 10), 10, 0, 10, 0, 200), 0.5, true),
        ];
        for (i, (case, library_frac, flagged)) in cases.iter().enumerate() {
            let kept = run_sb(case, *library_frac, StrandBiasAction::Flag).0;
            assert_eq!(kept.len(), 1, "case {i}");
            assert_eq!(kept[0].filter.is_some(), *flagged, "case {i}");
        }
    }

    #[test]
    fn bam_recount_retests_only_strand_flagged_indels() {
        let sb = Some("Strand_bias");
        // (variant, FILTER before, BAM alt fwd/rev at a balanced site, FILTER after)
        let cases = [
            (var(302, "A", "ACC", 20), sb, 9, 11, None), // balanced in the BAM: cleared
            (var(33, "CG", "C", 20), sb, 1, 19, sb),     // still skewed
            (var(302, "A", "ACC", 20), sb, 1, 0, sb),    // too few BAM alt reads to retest
            (snp(500, "A", 20), sb, 9, 11, sb),          // SNVs are not recounted
            (var(302, "A", "ACC", 20), Some("Potential_Artifact"), 9, 11, Some("Potential_Artifact")),
        ];
        for (v, before, fwd, rev, after) in cases {
            let v = Variant { filter: before.map(String::from), ..v };
            let bam = sb_case(v.clone(), fwd, rev, 50, 50, 1000);
            let out = recount_indel_strand_bias(&[v], &bam.read_record, &bam.cover_record, &bam.strand_map, 0.5, 0.01);
            assert_eq!(out[0].filter.as_deref(), after, "{} {fwd}/{rev}", generate_variant_name(&out[0]));
        }
    }

    // ---- left alignment ----

    /// `TCAAAAGCTT` - a 4bp A-run at indices 2..6 preceded by a C.
    const HOMOPOLYMER_REF: &[u8] = b"TCAAAAGCTT";

    /// Build a DEL the way `get_variants_from_cigar` does.
    fn del_at(refseq: &[u8], pos: usize, len: usize, allele_count: usize) -> Variant {
        let s = |r: std::ops::Range<usize>| std::str::from_utf8(&refseq[r]).unwrap().to_string();
        var(pos, &s(pos - 1..pos + len), &s(pos - 1..pos), allele_count)
    }

    /// Build an INS the way `get_variants_from_cigar` does.
    fn ins_at(refseq: &[u8], pos: usize, inserted: &str, allele_count: usize) -> Variant {
        let anchor = std::str::from_utf8(&refseq[pos - 1..pos]).unwrap();
        var(pos, anchor, &format!("{anchor}{inserted}"), allele_count)
    }

    #[test]
    fn left_align_variant_shifts_indels_to_the_leftmost_anchor() {
        let hp = HOMOPOLYMER_REF;
        // rCRS 560..=580, covering the poly-C run at 568-573: slice index `i` is 1-based coordinate 560 + i.
        let rcrs: &[u8] = b"CAAAGACACCCCCCACAGTTT";
        let anchorless = Variant { variant_type: "INS".into(), ..var(3, "-", "-", 2) };
        // (reference, input, expected (pos, REF, ALT))
        let cases = [
            // The deleted / inserted A moves to the base before the A-run, as `bcftools norm` reports it.
            (hp, del_at(hp, 5, 1, 3), (2, "CA", "C")),
            (hp, ins_at(hp, 6, "A", 3), (2, "C", "CA")),
            // A multi-base insertion rotates across an AG repeat.
            (b"TTAGAGAGC" as &[u8], ins_at(b"TTAGAGAGC", 8, "AG", 2), (2, "T", "TAG")),
            // A run reaching the reference start stops at the first possible anchor.
            (b"AAAAC", del_at(b"AAAAC", 3, 1, 2), (1, "AA", "A")),
            // Unique sequence, SNPs, anchorless and origin indels stay put.
            (b"ACGTTGCA", del_at(b"ACGTTGCA", 5, 1, 4), (5, "TG", "T")),
            (hp, var(4, "A", "G", 7), (4, "A", "G")),
            (hp, anchorless, (3, "-", "-")),
            (hp, var(0, "TC", "T", 5), (0, "TC", "T")),
            // rCRS 572 CC>C and 573 C>CC both normalize to 567 (cross-checked with `bcftools norm`).
            (rcrs, del_at(rcrs, 13, 1, 4), (567 - 559, "AC", "A")),
            (rcrs, ins_at(rcrs, 14, "C", 4), (567 - 559, "A", "AC")),
        ];
        for (refseq, v, want) in cases {
            let got = left_align_variant(&v, refseq);
            assert_eq!((got.pos, got.ref_allele.as_str(), got.alt_allele.as_str()), want, "{v:?}");
            assert_eq!((got.variant_type, got.allele_count), (v.variant_type, v.allele_count), "evidence is untouched");
        }
    }

    /// One bubble with two alt edges spelling the same 1 bp A-run deletion at different anchors.
    fn homopolymer_bubble_graph() -> GraphicalGenome {
        graph(
            &[("A1", json!({"pos": 0, "seq": "TCA"})), ("A2", json!({"pos": 7, "seq": "CTT"}))],
            &[
                ("E_ref", json!({"src": ["A1"], "dst": ["A2"], "seq": "AAAG", "reads": ["chrM_ref"], "variants": "7="})),
                ("E_alt1", json!({"src": ["A1"], "dst": ["A2"], "seq": "AAG", "reads": ["r1", "r2", "r3"], "variants": "5=1D1="})),
                ("E_alt2", json!({"src": ["A1"], "dst": ["A2"], "seq": "AAG", "reads": ["r4", "r5", "r6", "r7"], "variants": "3=1D3="})),
            ],
        )
    }

    #[test]
    fn reference_edge_with_ambiguous_base_is_an_exact_match() {
        let mut graph = graph(
            &[("A1", json!({"pos": 0, "seq": "CTACN"})), ("A2", json!({"pos": 7, "seq": "ATTCC"}))],
            &[("E_ref", json!({"src": ["A1"], "dst": ["A2"], "seq": "TT", "reads": ["chrM", "observed"]}))],
        );
        build::generate_cigar(&mut graph, "chrM", 5, 3000, 2);
        assert_eq!(graph.edges["E_ref"]["variants"], "7=");
        let (variants, _, _, _) = get_variant(&mut graph, 5, "chrM", 12, None);
        assert!(variants.is_empty());
    }

    #[test]
    fn graph_depth_and_matrix_exclude_only_the_reference_path() {
        let mut graph = homopolymer_bubble_graph();
        graph.edges.get_mut("E_ref").unwrap()["reads"] = json!(["chrM_ref", "sample_ref"]);
        let n = HOMOPOLYMER_REF.len();
        let (variants, depth, alt, cover) = get_variant(&mut graph, 3, "chrM_ref", n, Some(HOMOPOLYMER_REF));
        let variants = collapse_identical_records(variants, n);
        assert_eq!(depth[&variants[0].pos], 8);
        let (matrix, _, reads) = construct_matrix(&alt, &cover, &variants, true);
        assert_eq!(reads, ["r1", "r2", "r3", "r4", "r5", "r6", "r7", "sample_ref"]);
        assert_eq!(matrix.row(0).to_vec(), [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0]);
    }

    #[test]
    fn get_variant_left_align_merges_equivalent_spellings_and_their_reads() {
        let n = HOMOPOLYMER_REF.len();
        // Without alignment the two spellings stay separate records at their original anchors.
        let (variants, _, read_record, _) = get_variant(&mut homopolymer_bubble_graph(), 3, "chrM_ref", n, None);
        let mut names: Vec<String> = variants.iter().map(generate_variant_name).collect();
        names.sort();
        assert_eq!(names, ["m.3AA>A", "m.5AA>A"]);
        assert!(read_record.keys().all(|k| names.contains(k)));

        // Aligned, both records are keyed by the one name `construct_matrix` looks rows up by.
        let (variants, _, read_record, cover_record) =
            get_variant(&mut homopolymer_bubble_graph(), 3, "chrM_ref", n, Some(HOMOPOLYMER_REF));
        assert!(variants.iter().all(|v| generate_variant_name(v) == "m.2CA>C"));
        assert!(read_record.keys().chain(cover_record.keys()).all(|k| k == "m.2CA>C"));
        let mut alt: Vec<&str> = read_record["m.2CA>C"].iter().map(|r| r.as_str().unwrap()).collect();
        alt.sort();
        assert_eq!(alt, ["r1", "r2", "r3", "r4", "r5", "r6", "r7"]);
        let collapsed = collapse_identical_records(variants, n);
        assert_eq!((collapsed.len(), collapsed[0].allele_count), (1, 7), "evidence from both spellings sums");
    }

    #[test]
    fn vcf_header_declares_left_alignment_only_when_on() {
        for left_align in [true, false] {
            let path = std::env::temp_dir().join(format!("himito_left_align_{left_align}_{}.vcf", std::process::id()));
            let coverage: HashMap<usize, usize> = [(5, 30)].into_iter().collect();
            write_vcf(&[del_at(HOMOPOLYMER_REF, 5, 1, 3)], &coverage, &path, "s1", "chrM", 10, 0.1, left_align, None, None, &HashSet::new(), None, &[]).unwrap();
            let vcf = std::fs::read_to_string(&path).unwrap();
            assert_eq!(vcf.contains("##HimitoNormalization=left-aligned"), left_align);
        }
    }

    #[test]
    fn small_indel_at_ont_threshold_passes_above_and_is_artifact_below() {
        let rec = format_vcf_record(&var(100, "GA", "G", 18), 100, 0.15, false, None, false);
        assert!(rec.contains("\tPASS\t"), "HF 0.18 should pass at 0.15: {rec}");
        let rec = format_vcf_record(&var(100, "GA", "G", 11), 100, 0.15, false, None, false);
        assert!(rec.contains("Potential_Artifact"), "HF 0.11 should be flagged: {rec}");
    }

    #[test]
    fn indel_false_threshold_preset_by_data_type() {
        for (dt, preset) in [("ont-r9", 0.15), ("ont-r10", 0.15), ("ont-denoised", 0.15), ("pacbio", 0.1)] {
            assert_eq!(resolve_indel_false_threshold(dt, None), preset, "{dt}");
            assert_eq!(resolve_indel_false_threshold(dt, Some(0.05)), 0.05, "{dt}: an explicit value wins");
        }
    }

    // ---- BAM genotyping ----

    #[test]
    fn allele_span_starts_at_the_first_ref_base() {
        for (v, want) in [
            (snp(100, "A", 5), (100, "T", "A")),
            (del_at(HOMOPOLYMER_REF, 5, 1, 3), (4, "AA", "A")),
            (ins_at(HOMOPOLYMER_REF, 6, "A", 3), (5, "A", "AA")),
        ] {
            assert_eq!(allele_span(&v), want);
            // The variant name carries the same position, 1-based.
            assert!(generate_variant_name(&v).starts_with(&format!("m.{}", want.0 + 1)));
        }
    }

    #[test]
    fn genotype_window_flanks_pushes_out_of_homopolymers_and_pads() {
        let unique: Vec<u8> = b"ACGT".iter().cycle().take(40).copied().collect();
        // SNP at 20: [20 - 10, 21 + 10), then 2 more on each side.
        assert_eq!(genotype_window(&unique, (20, 21), false), Some((8, 33)));
        // Leaving the reference on either side: no window.
        assert_eq!(genotype_window(&unique, (3, 4), false), None);
        assert_eq!(genotype_window(&unique, (36, 37), false), None);
        // Window ends inside A-runs are pushed out of them before padding.
        let mut hp = unique.clone();
        hp[8..12].fill(b'A');
        hp[30..34].fill(b'A');
        assert_eq!(genotype_window(&hp, (20, 21), false), Some((6, 36)));
    }

    #[test]
    fn group_sites_merges_overlapping_ref_spans_but_never_a_snp_with_an_indel() {
        for (vs, want) in [
            // SNPs at the same base; m.302A>AC and m.302A>ACC, both anchored on base 302.
            (vec![snp(100, "A", 5), snp(100, "C", 4)], vec![vec![0, 1]]),
            (vec![var(302, "A", "AC", 3), var(302, "A", "ACC", 3)], vec![vec![0, 1]]),
            // Adjacent SNPs, and DELs whose REF spans [9, 11) and [11, 13) merely touch.
            (vec![snp(100, "A", 5), snp(101, "A", 5)], vec![vec![0], vec![1]]),
            (vec![var(10, "CA", "C", 3), var(12, "GT", "G", 3)], vec![vec![0], vec![1]]),
            // ONT: m.8170AT>A is the deletion error of the very T in m.8171T>A.
            (vec![var(8170, "AT", "A", 9), snp(8170, "A", 7)], vec![vec![1], vec![0]]),
        ] {
            assert_eq!(group_sites(&vs), want, "{vs:?}");
        }
    }

    #[test]
    fn score_segment_calls_the_best_haplotypes_and_gates_noise() {
        const REF: &[u8] = b"GATCCTAGGCATTGCAAGTCCGATAC";
        let mut alt = REF.to_vec();
        alt[12] = b'A'; // m.13T>A
        let haps = vec![REF.to_vec(), alt.clone()];
        let mut del = REF.to_vec();
        del.remove(12); // the SNP base is deleted from the read
        let mut noisy = REF.to_vec(); // 6 substitutions away from REF
        for i in [0, 3, 6, 9, 15, 18] {
            noisy[i] = if noisy[i] == b'A' { b'C' } else { b'A' };
        }
        // Junk read bases around the window must not count against any haplotype.
        let seg = |core: &[u8]| [&b"GGAC"[..], core, &b"CATT"[..]].concat();
        let best = |s: &[usize]| SegCall::Best(s.iter().copied().collect());
        assert_eq!(score_segment(&haps, &seg(REF), u32::MAX), best(&[0]));
        assert_eq!(score_segment(&haps, &seg(&alt), u32::MAX), best(&[1]));
        // A tie comes back as both indices: missing downstream, not REF.
        assert_eq!(score_segment(&haps, &seg(&del), u32::MAX), best(&[0, 1]));
        assert_eq!(score_segment(&haps, &seg(&noisy), 4), SegCall::TooNoisy);
        assert!(matches!(score_segment(&haps, &seg(&noisy), u32::MAX), SegCall::Best(_)));
    }

    const GENO_REF: &str = "GCTAGACATACATACATACACGTCAGCACGACTGTGCAGTGTGATCGCTAGTAGTAGTGT";

    /// GENO_REF[30] == 'A': m.31A>T.
    fn geno_snp() -> Variant {
        var(30, "A", "T", 5)
    }

    #[test]
    fn quality_cutoff_is_platform_specific_and_overridable() {
        assert_eq!(snv_cutoff("ont-denoised", None), 20);
        for platform in ["ont-r9", "ont-r10", "pacbio"] {
            assert_eq!(snv_cutoff(platform, None), 0);
        }
        assert_eq!(snv_cutoff("ont-denoised", Some(30)), 30);
        assert_eq!(snv_cutoff("ont-denoised", Some(0)), 0);
    }

    #[test]
    fn snv_quality_counts_are_inclusive_and_ignore_gaps_and_missing_qualities() {
        let path = std::env::temp_dir().join(format!("himito_quality_{}.sam", std::process::id()));
        let mut sam = String::from("@HD\tVN:1.6\n@SQ\tSN:chrM\tLN:60\n");
        for (i, (flag, cigar, seq, quality)) in [
            (0, "1M", "T", "5"), (16, "1M", "A", "?"), (0, "1M", "T", "4"),
            (0, "1M", "T", "*"), (0, "1M", "N", "I"), (1024, "1M", "T", "I"),
            (0, "1M1D1M", "TT", "II"), (0, "1M1N1M", "TT", "II"),
        ].iter().enumerate() {
            let pos = if cigar.len() == 2 { 31 } else { 30 };
            sam.push_str(&format!("r{i}\t{flag}\tchrM\t{pos}\t60\t{cigar}\t*\t0\t0\t{seq}\t{quality}\n"));
        }
        std::fs::write(&path, sam).unwrap();
        let q20 = SnvCounts::from_bam(&path, "chrM", 60, 20).unwrap().unwrap();
        let q30 = SnvCounts::from_bam(&path, "chrM", 60, 30).unwrap().unwrap();
        std::fs::remove_file(path).unwrap();
        assert_eq!(q20.counts(&geno_snp()), Some((1, 2)));
        assert_eq!(q30.counts(&geno_snp()), Some((0, 1)));
        assert!(q20.passes(&geno_snp(), 0.5));
        assert!(!q30.passes(&geno_snp(), 0.01));
        assert_eq!(q20.counts(&var(30, "AC", "A", 3)), None);
    }

    fn geno_path(name: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("test_data/genotype").join(name)
    }

    fn run_geno(
        sam: &str,
        variants: &[Variant],
    ) -> (HashMap<String, Vec<serde_json::Value>>, HashMap<String, HashSet<String>>) {
        genotype_from_bam(&geno_path(sam), GENO_REF.as_bytes(), "chrM", variants, u32::MAX, false)
    }

    #[test]
    fn genotype_from_bam_calls_ref_alt_and_leaves_ambiguous_reads_missing() {
        let name = "m.31A>T";
        let (rr, cr) = run_geno("reads.sam", &[geno_snp()]);
        let alt = alt_reads(&rr, name);
        let cover = &cr[name];

        assert!(cover.contains("r_ref") && !alt.contains("r_ref"), "r_ref is a decisive 0");
        assert!(cover.contains("r_alt") && alt.contains("r_alt"), "r_alt is a decisive 1");
        assert!(!cover.contains("r_del"), "SNP base deleted: REF/ALT tie -> NaN, not 0");
        assert!(!cover.contains("r_short"), "read ends inside the window -> not covered");
        // Primary + supplementary agree (both ALT): one call.
        assert!(cover.contains("r_split") && alt.contains("r_split"));
        assert!(!cover.contains("chrM") && !alt.contains("chrM"));
    }

    #[test]
    fn bam_matrix_excludes_the_reference_name() {
        let sam = std::fs::read_to_string(geno_path("reads.sam")).unwrap();
        let collision = sam.replace("r_alt\t", "chrM\t");
        let fixture = std::env::temp_dir().join(format!("himito_reference_qname_{}.sam", std::process::id()));
        std::fs::write(&fixture, collision).unwrap();
        let (alt, coverage) = genotype_from_bam(
            &fixture, GENO_REF.as_bytes(), "chrM", &[geno_snp()], u32::MAX, false,
        );
        let (matrix, _, reads) = construct_matrix(&alt, &coverage, &[geno_snp()], true);
        let col = |name| reads.iter().position(|read| read == name).unwrap();
        assert!(!reads.iter().any(|read| read == "chrM"));
        assert_eq!(matrix[[0, col("r_split")]], 1.0);
        std::fs::remove_file(fixture).unwrap();
    }

    #[test]
    fn graph_counts_drive_calling_even_when_final_bam_genotypes_differ() {
        let mut variant = geno_snp();
        variant.allele_count = 5;
        let depth = HashMap::from([(variant.pos, 50)]);
        let kept = filter_vcf_record(&[variant], &depth, 3, 0.05);
        assert_eq!(kept.len(), 1);
        let (alt, cover) = genotype_from_bam(
            &geno_path("reads.sam"), GENO_REF.as_bytes(), "chrM", &kept, GENOTYPE_MAX_ED_ONT, true,
        );
        let (matrix, _, reads) = construct_matrix(&alt, &cover, &kept, false);
        assert_eq!(reads, ["r_alt", "r_ref", "r_split"]);
        assert_eq!(matrix.row(0).to_vec(), [1.0, 0.0, 1.0]);
        assert!(format_vcf_record(&kept[0], depth[&kept[0].pos], 0.15, false, None, false)
            .contains("\tDP=50\tGT:AD:HF\t1:5:0.1"));
    }

    #[test]
    fn ont_final_genotyping_uses_a_clipped_flank_at_the_reference_end() {
        let v = var(3, "A", "T", 5);
        let name = generate_variant_name(&v);
        let (rr, cr) = genotype_from_bam(
            &geno_path("reads.sam"), GENO_REF.as_bytes(), "chrM", &[v], GENOTYPE_MAX_ED_ONT, true,
        );
        assert!(cr[&name].contains("r_ref"));
        assert!(!alt_reads(&rr, &name).contains("r_ref"));
    }

    #[test]
    fn genotype_from_bam_disagreeing_alignments_of_one_read_are_missing() {
        let name = "m.31A>T";
        let (rr, cr) = run_geno("split_disagree.sam", &[geno_snp()]);
        assert!(!cr[name].contains("r_split"));
        assert!(!alt_reads(&rr, name).contains("r_split"));
        assert!(!cr[name].contains("chrM"));
    }

    #[test]
    fn genotype_from_bam_scores_an_indel_site_and_feeds_construct_matrix() {
        let del = del_at(GENO_REF.as_bytes(), 30, 1, 4); // r_del carries it
        let (sname, dname) = ("m.31A>T", generate_variant_name(&del));
        let variants = vec![geno_snp(), del];
        let (rr, cr) = run_geno("reads.sam", &variants);
        assert!(alt_reads(&rr, &dname).contains("r_del"));
        assert!(cr[&dname].contains("r_ref") && !alt_reads(&rr, &dname).contains("r_ref"));

        let (m, vars, reads) = construct_matrix(&rr, &cr, &variants, true);
        let col = |n: &str| reads.iter().position(|r| r == n).unwrap();
        let row = |n: &str| vars.iter().position(|v| generate_variant_name(v) == n).unwrap();
        assert_eq!(m[[row(sname), col("r_alt")]], 1.0);
        assert_eq!(m[[row(sname), col("r_ref")]], 0.0);
        assert!(m[[row(sname), col("r_del")]].is_nan());
        assert_eq!(m[[row(&dname), col("r_del")]], 1.0);
        assert!(!reads.iter().any(|read| read == "chrM"));
    }

    #[test]
    fn genotype_from_bam_variant_without_a_window_has_no_coverage() {
        // The window would cross the origin: no read can call it.
        let v = var(3, "A", "T", 5);
        let name = generate_variant_name(&v);
        let (rr, cr) = run_geno("reads.sam", &[v]);
        assert!(alt_reads(&rr, &name).is_empty());
        assert!(cr[&name].is_empty());
    }

    #[test]
    fn genotype_from_bam_matches_ref_name_when_chrm_is_not_tid_zero() {
        let name = "m.31A>T";
        let (rr, cr) = run_geno("reads_second_contig.sam", &[geno_snp()]);
        let (rr0, cr0) = run_geno("reads.sam", &[geno_snp()]);
        assert!(alt_reads(&rr, name).contains("r_alt"));
        assert_eq!(alt_reads(&rr, name), alt_reads(&rr0, name));
        assert_eq!(cr[name], cr0[name]);
    }

    #[test]
    fn genotype_from_bam_unknown_ref_name_returns_empty_coverage() {
        let name = "m.31A>T";
        let (rr, cr) = genotype_from_bam(
            &geno_path("reads_second_contig.sam"), GENO_REF.as_bytes(), "not_a_contig", &[geno_snp()], u32::MAX, false,
        );
        assert!(alt_reads(&rr, name).is_empty());
        assert!(cr[name].is_empty());
    }

    #[test]
    fn final_matrix_omits_reads_exclusive_to_rejected_rescues() {
        let variant = geno_snp();
        let (alt, mut cover) = run_geno("reads.sam", &[variant.clone()]);
        cover.insert("m.50C>G".into(), HashSet::from(["rejected_only".into()]));
        let (matrix, _, reads) = construct_matrix(&alt, &cover, &[variant], false);
        assert_eq!(reads, ["r_alt", "r_ref", "r_split"]);
        assert_eq!(matrix.row(0).to_vec(), [1.0, 0.0, 1.0]);
    }
    /// Variant x read matrix from `(pos, alt reads)` rows over `n` full-length reads `r000..`;
    /// reads listed in `missing` are uncovered at every site.
    fn sh_matrix(n: usize, rows: &[(usize, Vec<usize>)], missing: &[usize]) -> (Array2<f64>, Vec<Variant>, Vec<String>) {
        let reads: Vec<String> = (0..n).map(|i| format!("r{i:03}")).collect();
        let vars: Vec<Variant> = rows.iter().map(|(p, alt)| var(*p, "A", "G", alt.len())).collect();
        let mut m = Array2::<f64>::zeros((rows.len(), n));
        for (r, (_, alt)) in rows.iter().enumerate() {
            for &c in alt { m[[r, c]] = 1.0; }
            for &c in missing { m[[r, c]] = f64::NAN; }
        }
        (m, vars, reads)
    }
    fn names(xs: &[usize]) -> HashSet<String> { xs.iter().map(|i| format!("r{i:03}")).collect() }

    #[test]
    fn second_haplotype_reads_are_ref_at_own_variants_and_share_linked_variants() {
        // 100 reads; reads 0..5 are foreign: REF at three of the sample's own homoplasmic variants,
        // ALT at three variants of their own. Site 500 is shared by both haplotypes.
        let foreign: Vec<usize> = (0..5).collect();
        let own: Vec<usize> = (5..100).collect();
        let all: Vec<usize> = (0..100).collect();
        let rows = vec![
            (500, all.clone()),
            (1000, own.clone()), (3000, own.clone()), (6000, own.clone()),
            (9000, foreign.clone()), (12000, foreign.clone()), (15000, foreign.clone()),
            (7000, vec![50, 51, 52, 53]), // an ordinary heteroplasmy on the sample's own reads
        ];
        let (m, vars, reads) = sh_matrix(100, &rows, &[]);
        let found = detect_second_haplotype(&m, &vars, &reads, "chrM");
        assert_eq!(found.reads, names(&foreign));
        let expect: HashSet<String> = ["m.9001A>G", "m.12001A>G", "m.15001A>G"].iter().map(|s| s.to_string()).collect();
        assert_eq!(found.variants, expect, "own, shared and unrelated variants stay unflagged");
    }

    #[test]
    fn a_lineage_inside_the_sample_is_not_a_second_haplotype() {
        // Six perfectly linked private variants on 20 reads that keep every homoplasmic variant:
        // linked heteroplasmies without reversions are a lineage.
        let all: Vec<usize> = (0..100).collect();
        let clade: Vec<usize> = (0..20).collect();
        let mut rows = vec![(1000, all.clone()), (3000, all.clone()), (6000, all.clone())];
        rows.extend([2000, 4000, 8000, 10000, 12000, 14000].iter().map(|&p| (p, clade.clone())));
        let (m, vars, reads) = sh_matrix(100, &rows, &[]);
        assert_eq!(detect_second_haplotype(&m, &vars, &reads, "chrM"), SecondHaplotype::default());

        // Scattered REF calls at homoplasmic sites (errors on different reads) are not linked either.
        let rows: Vec<(usize, Vec<usize>)> = (0..6)
            .map(|k| (1000 + 2000 * k, (0..100).filter(|c| (c + 17 * k) % 25 != 0).collect()))
            .collect();
        let (m, vars, reads) = sh_matrix(100, &rows, &[]);
        assert_eq!(detect_second_haplotype(&m, &vars, &reads, "chrM"), SecondHaplotype::default());
    }

    #[test]
    fn second_haplotype_handles_high_fractions_clusters_and_the_reference_read() {
        // 38% contamination: the sample's own variants are no longer homoplasmic but still the consensus.
        let foreign: Vec<usize> = (0..38).collect();
        let own: Vec<usize> = (38..100).collect();
        let rows = vec![
            (1000, own.clone()), (3000, own.clone()), (6000, own.clone()),
            (9000, foreign.clone()), (12000, foreign.clone()), (15000, foreign.clone()),
        ];
        let (m, vars, reads) = sh_matrix(100, &rows, &[]);
        assert_eq!(detect_second_haplotype(&m, &vars, &reads, "chrM").reads, names(&foreign));

        // The same differences packed within 50 bp are one locus, not a haplotype.
        let near: Vec<(usize, Vec<usize>)> = rows.iter().enumerate().map(|(i, (_, a))| (3000 + 5 * i, a.clone())).collect();
        let (m, vars, reads) = sh_matrix(100, &near, &[]);
        assert!(detect_second_haplotype(&m, &vars, &reads, "chrM").reads.is_empty());

        // A reference pseudo-read (REF everywhere) never joins, and partial reads are judged on what they cover.
        let foreign: Vec<usize> = (1..6).collect();
        let own: Vec<usize> = (6..100).collect();
        let rows = vec![
            (1000, own.clone()), (3000, own.clone()), (6000, own.clone()),
            (9000, foreign.clone()), (12000, foreign.clone()), (15000, foreign.clone()),
        ];
        let (m, vars, mut reads) = sh_matrix(100, &rows, &[99]);
        reads[0] = "chrM".to_string();
        let found = detect_second_haplotype(&m, &vars, &reads, "chrM");
        assert_eq!(found.reads, names(&foreign));
    }

    #[test]
    fn second_haplotype_flag_joins_other_vcf_filters() {
        let rec = format_vcf_record(&var(100, "A", "G", 5), 100, 0.15, false, None, true);
        assert!(rec.contains("\tSecond_haplotype\t"), "{rec}");
        let rec = format_vcf_record(&var(100, "GA", "G", 5), 100, 0.15, false, None, true);
        assert!(rec.contains("Potential_Artifact;Second_haplotype"), "{rec}");
        assert!(format_vcf_record(&var(100, "A", "G", 5), 100, 0.15, false, None, false).contains("\tPASS\t"));
    }
    #[test]
    fn a_rare_haplotype_close_to_the_samples_own_is_found_after_the_others() {
        // Own reads 50..200; distant foreign reads 0..45; reads 45..50 are a rare haplotype that
        // shares half of the sample's own variants, so the first round does not assign them.
        let far: Vec<usize> = (0..45).collect();
        let near: Vec<usize> = (45..50).collect();
        let own: Vec<usize> = (50..200).collect();
        let own_near: Vec<usize> = (45..200).collect();
        let mut rows: Vec<(usize, Vec<usize>)> = Vec::new();
        for k in 0..6 { rows.push((500 + 1000 * k, own.clone())); }        // own only
        for k in 0..6 { rows.push((6500 + 1000 * k, own_near.clone())); }  // own + near
        for k in 0..4 { rows.push((12600 + 500 * k, far.clone())); }
        for k in 0..4 { rows.push((14700 + 400 * k, near.clone())); }
        let (m, vars, reads) = sh_matrix(200, &rows, &[]);
        let first = second_haplotype_round(&m, &vars, &reads, "chrM");
        assert_eq!(first.len(), 45, "the close haplotype is hidden in the first round");
        let found = detect_second_haplotype(&m, &vars, &reads, "chrM");
        assert_eq!(found.reads, names(&(0..50).collect::<Vec<_>>()));
        assert_eq!(found.variants.len(), 8);
    }

    #[test]
    fn foreign_reads_are_numbered_by_haplotype_from_two() {
        // The matrix of `a_rare_haplotype_close_to_the_samples_own_is_found_after_the_others`.
        let far: Vec<usize> = (0..45).collect();
        let near: Vec<usize> = (45..50).collect();
        let own: Vec<usize> = (50..200).collect();
        let own_near: Vec<usize> = (45..200).collect();
        let mut rows: Vec<(usize, Vec<usize>)> = Vec::new();
        for k in 0..6 { rows.push((500 + 1000 * k, own.clone())); }
        for k in 0..6 { rows.push((6500 + 1000 * k, own_near.clone())); }
        for k in 0..4 { rows.push((12600 + 500 * k, far.clone())); }
        for k in 0..4 { rows.push((14700 + 400 * k, near.clone())); }
        let (m, vars, reads) = sh_matrix(200, &rows, &[]);
        let found = detect_second_haplotype(&m, &vars, &reads, "chrM");
        assert_eq!(found.n_foreign(), 2);
        assert_eq!(found.haplotype_of["r000"], 2, "1 is the sample's own haplotype");
        assert_eq!(found.haplotype_of["r047"], 3);
        assert_eq!(found.haplotype_of.len(), 50);
        assert!(found.unclustered.is_empty());
        assert_eq!(found.excluded(), found.reads);
    }

    #[test]
    fn an_even_mixture_is_split_the_same_way_every_time() {
        // 50/50: both halves form a group of 50. Which one is the sample's own must not
        // depend on hash order.
        let a: Vec<usize> = (0..50).collect();
        let b: Vec<usize> = (50..100).collect();
        let mut rows: Vec<(usize, Vec<usize>)> = Vec::new();
        for k in 0..6 { rows.push((1000 + 2000 * k, a.clone())); }
        for k in 0..6 { rows.push((2000 + 2000 * k, b.clone())); }
        let (m, vars, reads) = sh_matrix(100, &rows, &[]);
        for _ in 0..20 {
            let found = detect_second_haplotype(&m, &vars, &reads, "chrM");
            assert_eq!(found.reads, names(&b), "the group holding the lowest read index is the sample's own");
        }
    }

    #[test]
    fn a_single_read_that_reverts_the_backbone_is_foreign() {
        // 100 reads, eight homoplasmic sites. Read 7 is REF at five of them and ALT at three,
        // like a lone read of another haplogroup. Read 9 has one REF call (an error).
        let all_but = |skip: &[usize]| (0..100).filter(|c| !skip.contains(c)).collect::<Vec<usize>>();
        let mut rows: Vec<(usize, Vec<usize>)> = Vec::new();
        for k in 0..5 { rows.push((1000 + 1000 * k, all_but(&[7]))); }
        rows.push((7000, all_but(&[9])));
        rows.push((8000, all_but(&[])));
        rows.push((9000, all_but(&[])));
        let (m, vars, reads) = sh_matrix(100, &rows, &[]);
        let found = detect_second_haplotype(&m, &vars, &reads, "chrM");
        assert!(found.reads.is_empty() && found.variants.is_empty(), "one read is not a haplotype");
        assert_eq!(found.unclustered, names(&[7]));
        assert_eq!(found.excluded(), names(&[7]));
        assert_eq!(found.n_foreign(), 0);
    }

    #[test]
    fn a_read_needs_four_separated_reversions_to_be_foreign() {
        // Read 3 is REF at three backbone sites only; read 5 at four sites packed within 50 bp.
        let all_but = |skip: &[usize]| (0..100).filter(|c| !skip.contains(c)).collect::<Vec<usize>>();
        let mut rows: Vec<(usize, Vec<usize>)> = Vec::new();
        for k in 0..3 { rows.push((1000 + 1000 * k, all_but(&[3]))); }
        for k in 0..4 { rows.push((6000 + 10 * k, all_but(&[5]))); }
        for k in 0..4 { rows.push((9000 + 1000 * k, all_but(&[]))); }
        let (m, vars, reads) = sh_matrix(100, &rows, &[]);
        assert_eq!(detect_second_haplotype(&m, &vars, &reads, "chrM"), SecondHaplotype::default());
    }

    #[test]
    fn strip_reads_keeps_the_chosen_reads_and_always_the_reference() {
        let two_edges = || graph(
            &[("A1", json!({"pos": 0, "seq": "A"})), ("A2", json!({"pos": 10, "seq": "C"}))],
            &[
                ("E1", json!({"src": ["A1"], "dst": ["A2"], "seq": "", "reads": ["r1", "r2", "chrM"]})),
                ("E2", json!({"src": ["A1"], "dst": ["A2"], "seq": "", "reads": ["r2"]})),
            ],
        );
        let set = |xs: &[&str]| xs.iter().map(|s| s.to_string()).collect::<HashSet<String>>();

        let mut g = two_edges();
        strip_reads(&mut g, &ReadSet::Without(&set(&["r2"])), "chrM");
        assert_eq!(edge_reads(&g, "E1"), set(&["r1", "chrM"]));
        assert!(edge_reads(&g, "E2").is_empty());

        let mut g = two_edges();
        strip_reads(&mut g, &ReadSet::Only(&set(&["r2"])), "chrM");
        assert_eq!(edge_reads(&g, "E1"), set(&["r2", "chrM"]), "the reference path stays");
        assert_eq!(edge_reads(&g, "E2"), set(&["r2"]));

        let mut g = two_edges();
        strip_reads(&mut g, &ReadSet::All, "chrM");
        assert_eq!(edge_reads(&g, "E1"), set(&["r1", "r2", "chrM"]));
    }

    #[test]
    fn write_bam_subset_keeps_every_alignment_of_the_chosen_reads() {
        // reads.sam: r_ref, r_alt, r_del, r_short, and r_split twice (primary + supplementary).
        let set = |xs: &[&str]| xs.iter().map(|s| s.to_string()).collect::<HashSet<String>>();
        let names_in = |reads: &ReadSet| {
            let out = std::env::temp_dir().join(format!("himito_subset_{}.bam", std::process::id()));
            let kept = write_bam_subset(&geno_path("reads.sam"), reads, &out).unwrap();
            let mut names: Vec<String> = BamReader::from_path(&out).unwrap().records()
                .map(|r| String::from_utf8_lossy(r.unwrap().qname()).to_string())
                .collect();
            std::fs::remove_file(&out).unwrap();
            names.sort();
            assert_eq!(kept, names.len());
            names
        };
        assert_eq!(names_in(&ReadSet::Without(&set(&["r_alt", "r_split"]))), ["r_del", "r_ref", "r_short"]);
        assert_eq!(names_in(&ReadSet::Only(&set(&["r_ref", "r_split"]))), ["r_ref", "r_split", "r_split"]);
    }

    #[test]
    fn read_assignment_gives_every_read_its_haplotype() {
        let reads: Vec<String> = ["r4", "r1", "r3", "r2"].iter().map(|s| s.to_string()).collect();
        let second = SecondHaplotype {
            reads: HashSet::from(["r2".to_string(), "r4".to_string()]),
            haplotype_of: HashMap::from([("r2".to_string(), 2), ("r4".to_string(), 3)]),
            unclustered: HashSet::from(["r3".to_string()]),
            ..SecondHaplotype::default()
        };
        assert_eq!(read_assignment_tsv(&reads, &second), "read\thaplotype\nr1\t1\nr2\t2\nr3\tNA\nr4\t3\n");
        assert_eq!(read_assignment_tsv(&reads[..1], &SecondHaplotype::default()), "read\thaplotype\nr4\t1\n");
    }

    #[test]
    fn record_filters_is_what_the_vcf_record_shows() {
        // (variant, depth, exempt from the indel-artifact rule, second haplotype)
        let mut flagged = var(200, "A", "G", 50);
        flagged.filter = Some("Strand_bias".to_string());
        let cases = [
            (var(100, "A", "G", 5), 100, false, false),
            (var(100, "GA", "G", 5), 100, false, false),
            (var(100, "GA", "G", 5), 100, true, false),
            (var(100, "GA", "G", 5), 100, false, true),
            (flagged, 100, false, false),
        ];
        let expect = ["PASS", "Potential_Artifact", "PASS", "Potential_Artifact;Second_haplotype", "Strand_bias"];
        for ((v, dp, skip, second), want) in cases.iter().zip(expect) {
            let filters = record_filters(v, *dp, 0.15, *skip, *second);
            let shown = if filters.is_empty() { "PASS".to_string() } else { filters.join(";") };
            assert_eq!(shown, want);
            let record = format_vcf_record(v, *dp, 0.15, *skip, None, *second);
            assert_eq!(record.split('\t').nth(6).unwrap(), want);
        }
    }
}

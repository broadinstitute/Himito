use std::collections::{BTreeSet, HashMap};
use anyhow::{bail,Context, Result};
use rust_htslib::bcf::{Read, Reader}; // Read trait must be in scope for .records()
use std::io::{BufWriter, Write};
use std::fs::File;
use log::{info, warn};

/// Minimal reads a variant must be present in / absent from to be informative.
const MIN_PRESENCE: usize = 2;
/// Alleles at or above this frequency are sample-wide annotations, not tree mutations.
const HOMOPLASMY_HF: f64 = 0.95;
const MIN_ABSENCE: usize = 1;
/// Minimal reads backing a reported haplotype.
const MIN_READS: usize = 3;

// ─── Tree data structure ──────────────────────────────────────────────────────

pub struct Node {
    pub id: usize,
    pub label: String,
    pub is_leaf: bool,
    /// IDs of child nodes (empty for leaves)
    pub children: Vec<usize>,
    /// ID of the parent node (None for root)
    pub parent: Option<usize>,
    /// Branch length to parent (0.0 for root)
    pub branch_length: f64,
    /// Number of reads that map to this leaf (0 for internal nodes)
    pub read_count: usize,
}

pub struct Tree {
    pub nodes: Vec<Node>,
    pub root: usize,
}

impl Tree {
    /// Sum of `read_count` over all leaves in the subtree rooted at `node_id`.
    pub fn subtree_read_count(&self, node_id: usize) -> usize {
        let mut total = 0usize;
        let mut stack = vec![node_id];
        while let Some(id) = stack.pop() {
            if self.nodes[id].is_leaf {
                total += self.nodes[id].read_count;
            }
            for &child in &self.nodes[id].children {
                stack.push(child);
            }
        }
        total
    }
}

pub struct DistMatrix {
    /// Haplotype labels in row/column order (same order as `HaplotypeMatrix::haplotypes`)
    pub labels: Vec<String>,
    /// `data[i][j]` = normalised Hamming distance between haplotype i and j.
    pub data: Vec<Vec<f64>>,
}

/// Pairwise Hamming distance over jointly covered sites; a pair sharing no covered site gets the mean of the others (0 if none).
pub fn hamming_distance_matrix(matrix: &HaplotypeMatrix) -> DistMatrix {
    let n = matrix.haplotypes.len();
    let labels: Vec<String> = matrix.haplotypes.iter().map(|h| h.id.clone()).collect();
    let mut data = vec![vec![0.0f64; n]; n];

    for i in 0..n {
        for j in (i + 1)..n {
            let mut diff = 0usize;
            let mut compared = 0usize;
            for (a, b) in matrix.haplotypes[i].profile.iter().zip(&matrix.haplotypes[j].profile) {
                if let (Some(a), Some(b)) = (a, b) {
                    compared += 1;
                    if a != b {
                        diff += 1;
                    }
                }
            }
            let d = if compared > 0 {
                diff as f64 / compared as f64
            } else {
                f64::NAN
            };
            data[i][j] = d;
            data[j][i] = d;
        }
    }

    let mut sum = 0.0;
    let mut count = 0usize;
    for i in 0..n {
        for j in (i + 1)..n {
            if data[i][j].is_finite() {
                sum += data[i][j];
                count += 1;
            }
        }
    }
    let mean = if count > 0 { sum / count as f64 } else { 0.0 };
    for i in 0..n {
        for j in (i + 1)..n {
            if !data[i][j].is_finite() {
                data[i][j] = mean;
                data[j][i] = mean;
            }
        }
    }

    DistMatrix { labels, data }
}


// ─── Neighbor-Joining ─────────────────────────────────────────────────────────

/// Neighbor-Joining tree over the haplotypes, rooted at the ancestral haplotype's parent when there is one.
pub fn neighbor_joining(hap_matrix: &HaplotypeMatrix) -> Result<Tree> {
    let dist = hamming_distance_matrix(hap_matrix);
    let n = dist.labels.len();
    if n < 2 {
        bail!("Need at least 2 haplotypes to build a tree, found {n}");
    }

    // ── Initialise leaf nodes ────────────────────────────────────────────────
    let mut nodes: Vec<Node> = dist
        .labels
        .iter()
        .enumerate()
        .map(|(i, label)| Node {
            id: i,
            label: label.clone(),
            is_leaf: true,
            children: vec![],
            parent: None,
            branch_length: 0.0,
            read_count: hap_matrix.haplotypes[i].count,
        })
        .collect();

    // `active[pos]` = node ID; `d[pos_i][pos_j]` = distance between them.
    let mut active: Vec<usize> = (0..n).collect();
    let mut d: Vec<Vec<f64>> = dist.data.clone();

    // ── Main NJ loop ─────────────────────────────────────────────────────────
    while active.len() > 2 {
        let m = active.len();

        // Row sums (r_i = sum_k d[i][k], d[i][i]=0 so the diagonal is free)
        let row_sums: Vec<f64> = (0..m)
            .map(|i| (0..m).map(|j| d[i][j]).sum::<f64>())
            .collect();

        // Find (best_i, best_j) minimising Q[i][j] = (m-2)*d[i][j] - r_i - r_j
        let (mut best_i, mut best_j) = (0, 1);
        let mut best_q = f64::MAX;
        for i in 0..m {
            for j in (i + 1)..m {
                let q = (m as f64 - 2.0) * d[i][j] - row_sums[i] - row_sums[j];
                if q < best_q {
                    best_q = q;
                    best_i = i;
                    best_j = j;
                }
            }
        }

        // Branch lengths from new internal node u to best_i and best_j
        let d_ij    = d[best_i][best_j];
        let delta_i = (d_ij / 2.0
            + (row_sums[best_i] - row_sums[best_j]) / (2.0 * (m as f64 - 2.0)))
            .max(0.0);
        let delta_j = (d_ij - delta_i).max(0.0);

        // Create internal node u
        let u_id = nodes.len();
        nodes[active[best_i]].branch_length = delta_i;
        nodes[active[best_i]].parent        = Some(u_id);
        nodes[active[best_j]].branch_length = delta_j;
        nodes[active[best_j]].parent        = Some(u_id);
        nodes.push(Node {
            id:            u_id,
            label:         format!("INT{u_id}"),
            is_leaf:       false,
            children:      vec![active[best_i], active[best_j]],
            parent:        None,
            branch_length: 0.0,
            read_count:    0,
        });

        // New distances: d[u][k] = (d[best_i][k] + d[best_j][k] - d_ij) / 2
        let remaining: Vec<usize> = (0..m)
            .filter(|&k| k != best_i && k != best_j)
            .collect();
        let new_row: Vec<f64> = remaining
            .iter()
            .map(|&k| (0.5 * (d[best_i][k] + d[best_j][k] - d_ij)).max(0.0))
            .collect();

        let new_m = remaining.len() + 1;
        let mut new_d = vec![vec![0.0f64; new_m]; new_m];
        for (ni, &ri) in remaining.iter().enumerate() {
            for (nj, &rj) in remaining.iter().enumerate() {
                new_d[ni][nj] = d[ri][rj];
            }
            new_d[ni][new_m - 1] = new_row[ni];
            new_d[new_m - 1][ni] = new_row[ni];
        }

        let new_active: Vec<usize> = remaining
            .iter()
            .map(|&ri| active[ri])
            .chain(std::iter::once(u_id))
            .collect();

        active = new_active;
        d = new_d;
    }

    // ── Final join: connect the last two active nodes under a root ───────────
    let root_id  = nodes.len();
    let d_last   = d[0][1];
    let half     = (d_last / 2.0).max(0.0);

    nodes[active[0]].branch_length = half;
    nodes[active[0]].parent        = Some(root_id);
    nodes[active[1]].branch_length = half;
    nodes[active[1]].parent        = Some(root_id);

    nodes.push(Node {
        id:            root_id,
        label:         "ROOT".to_string(),
        is_leaf:       false,
        children:      vec![active[0], active[1]],
        parent:        None,
        branch_length: 0.0,
        read_count:    0,
    });

    let mut tree = Tree { nodes, root: root_id };

    // ── Re-root at ancestral haplotype's parent (outgroup rooting) ───────────
    if let Some(og_hap) = pick_outgroup(hap_matrix) {
        reroot_at_outgroup_parent(&mut tree, &og_hap.id);
        eprintln!(
            "      Rooted at parent of ancestral haplotype ({}) — outgroup rooting",
            og_hap.id
        );
    }

    Ok(tree)
}

/// The ancestral (covered, no-alt) haplotype used as the NJ outgroup: best covered, then most reads, then earliest.
fn pick_outgroup(hm: &HaplotypeMatrix) -> Option<&Haplotype> {
    let covered = |h: &Haplotype| h.profile.iter().filter(|c| c.is_some()).count();
    hm.haplotypes
        .iter()
        .filter(|h| !h.profile.contains(&Some(1)) && covered(h) > 0)
        .min_by_key(|h| std::cmp::Reverse((covered(h), h.count)))
}

/// Re-root `tree` so that the parent of `outgroup_label` becomes the new root.
fn reroot_at_outgroup_parent(tree: &mut Tree, outgroup_label: &str) {
    // Find the outgroup leaf
    let og_id = match tree.nodes.iter().find(|n| n.label == outgroup_label) {
        Some(n) => n.id,
        None    => return,
    };
    // The new root will be the outgroup's direct parent
    let new_root = match tree.nodes[og_id].parent {
        Some(p) => p,
        None    => return, // outgroup is already the root
    };
    if new_root == tree.root {
        // Already correctly rooted (outgroup's parent IS the old root)
        return;
    }

    // Collect path from new_root up to (and including) old root, capturing branch lengths BEFORE any modification.
    let mut path: Vec<usize>  = vec![new_root];
    let mut bls:  Vec<f64>    = vec![tree.nodes[new_root].branch_length];
    let mut cur = new_root;
    loop {
        match tree.nodes[cur].parent {
            Some(p) => {
                path.push(p);
                bls.push(tree.nodes[p].branch_length);
                if p == tree.root {
                    break;
                }
                cur = p;
            }
            None => break,
        }
    }

    // Reverse edges: for each consecutive pair (child, parent) in path, make child the new parent.
    for i in 0..path.len().saturating_sub(1) {
        let child  = path[i];
        let parent = path[i + 1];

        tree.nodes[parent].children.retain(|&c| c != child);
        tree.nodes[child].children.push(parent);
        tree.nodes[parent].parent        = Some(child);
        tree.nodes[parent].branch_length = bls[i]; // edge length stays the same
    }

    tree.nodes[new_root].parent        = None;
    tree.nodes[new_root].branch_length = 0.0;
    tree.root = new_root;

    // If the old root has become a unary node, collapse it: attach its single child directly to new_root.
    let old_root = *path.last().unwrap();
    if tree.nodes[old_root].children.len() == 1 {
        let sole_child = tree.nodes[old_root].children[0];
        let combined_bl =
            tree.nodes[old_root].branch_length + tree.nodes[sole_child].branch_length;

        // Replace old_root with sole_child in its parent's children
        let old_root_parent = tree.nodes[old_root].parent.unwrap();
        let pos = tree.nodes[old_root_parent]
            .children
            .iter()
            .position(|&c| c == old_root)
            .unwrap();
        tree.nodes[old_root_parent].children[pos] = sole_child;
        tree.nodes[sole_child].parent        = Some(old_root_parent);
        tree.nodes[sole_child].branch_length = combined_bl;
    }
}

/// One unique binary profile and the set of reads that share it.
pub struct Haplotype {
    pub id: String,
    /// State over filtered variants (`profile[v]` = `Some(0)`, `Some(1)`, or `None`)
    pub profile: Vec<Option<u8>>,
    pub reads: Vec<String>,
    pub count: usize,
}

/// Haplotypes together with the (shared) variant list.
pub struct HaplotypeMatrix {
    pub variants: Vec<String>,
    pub haplotypes: Vec<Haplotype>,
}

/// HF (heteroplasmic fraction) keyed by Himito variant ID (e.g. "m.13376T>C").
pub type HfMap = HashMap<String, f64>;

/// Binary matrix after filtering.
pub struct BinaryMatrix {
    pub variants: Vec<String>,
    pub reads: Vec<String>,
    pub data: Vec<Vec<Option<u8>>>,
}

/// Every row of a Himito `.matrix.csv`, binarised but **unfiltered**.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RawMatrix {
    pub variants: Vec<String>,
    pub reads: Vec<String>,
    pub data: Vec<Vec<Option<u8>>>,
}

/// Read the first valid HF for each PASS allele and the reference name from the header.
fn parse_vcf(vcf_path: &str) -> Result<(HfMap, Option<String>)> {
    let mut reader = Reader::from_path(vcf_path)
        .with_context(|| format!("Cannot read VCF: {vcf_path}"))?;
    use rust_htslib::bcf::header::HeaderRecord;
    let headers = reader.header().header_records();
    let reference_name = headers.iter().find_map(|record| match record {
        HeaderRecord::Generic { key, value } if key == "reference" => Some(value.clone()),
        _ => None,
    });
    // `call` writes this only when indels were left-aligned.
    let left_aligned = headers.iter().any(|rec| {
        matches!(
            rec,
            HeaderRecord::Generic { key, .. }
                if key == "HimitoNormalization"
        )
    });
    if !left_aligned {
        warn!(
            "VCF was not left-aligned; homopolymer indels may be split across several variant names; re-run `Himito call` without `--no-left-align`"
        );
    }
    let mut map = HfMap::new();

    for result in reader.records() {
        #[allow(unused_mut)] // rec.format(b"HF") requires &mut self in rust_htslib
        let mut rec = result?;

        // Only lineage-informative if the call itself is trustworthy.
        if !rec.has_filter("PASS".as_bytes()) {
            continue;
        }

        // Extract position (0-based in htslib → 1-based in VCF/Himito IDs)
        let pos = rec.pos() + 1;

        let (ref_allele, alt_alleles): (String, Vec<String>) = {
            let alleles = rec.alleles();
            let ref_allele = std::str::from_utf8(alleles[0]).unwrap_or("").to_owned();
            let alts = alleles
                .iter()
                .skip(1)
                .map(|a| std::str::from_utf8(a).unwrap_or("").to_owned())
                .collect();
            (ref_allele, alts)
        };

        // HF (else AF) of the first sample: one value per ALT, or a single shared value.
        let hf_data = rec
            .format(b"HF")
            .float()
            .or_else(|_| rec.format(b"AF").float())
            .ok();
        for (alt_idx, alt_allele) in alt_alleles.iter().enumerate() {
            let hf_val = hf_data
                .as_ref()
                .and_then(|d| d.get(0).and_then(|s| s.get(alt_idx).or_else(|| s.first())));
            let Some(&hf_val) = hf_val else { continue };
            let hf = hf_val as f64;
            if (0.0..=1.0).contains(&hf) {
                let vid = format!("m.{pos}{ref_allele}>{alt_allele}");
                // The first record wins on a duplicated variant id.
                map.entry(vid).or_insert(hf);
            }
        }
    }
    Ok((map, reference_name))
}

/// How a variant's heteroplasmic frequency is judged during matrix filtering.
pub enum HfFilter {
    /// Use PASS VCF frequencies, except for collapsed tract alleles, which use their matrix frequency.
    FromVcf { map: HfMap, min: f64, max: f64 },
    /// Keep variants whose matrix frequency lies in `[min, max)`.
    FromMatrix { min: f64, max: f64 },
}

impl HfFilter {
    fn admits_export(&self, name: &str) -> bool {
        match self {
            Self::FromVcf { map, .. } => map.contains_key(name),
            Self::FromMatrix { .. } => parse_variant_name(name).is_some(),
        }
    }

    fn keeps(&self, vid: &str, freq: f64, tracts: &[crate::tracts::Tract]) -> bool {
        match self {
            HfFilter::FromVcf { map, min, max } => {
                if map.get(vid).is_some_and(|&h| h >= f64::from(HOMOPLASMY_HF as f32)) {
                    return false;
                }
                if crate::tracts::is_tract_allele(vid, tracts) {
                    freq >= *min && freq < max.min(HOMOPLASMY_HF)
                } else {
                    // VCF HF is stored as f32: compare at that precision so 0.95
                    // is consistently excluded from search and included in the fixed set.
                    map.get(vid).is_some_and(|&h| {
                        let h = h as f32;
                        h >= *min as f32 && h < max.min(HOMOPLASMY_HF) as f32
                    })
                }
            }
            HfFilter::FromMatrix { min, max } => freq >= *min && freq < max.min(HOMOPLASMY_HF),
        }
    }
    /// Whether the frequency this filter judges `vid` by reaches the tree ceiling (`--max-hf`, at most 0.95).
    fn above_ceiling(&self, vid: &str, freq: f64, tracts: &[crate::tracts::Tract]) -> bool {
        match self {
            HfFilter::FromVcf { map, max, .. } if !crate::tracts::is_tract_allele(vid, tracts) => {
                map.get(vid).is_some_and(|&h| h as f32 >= max.min(HOMOPLASMY_HF) as f32)
            }
            HfFilter::FromVcf { max, .. } | HfFilter::FromMatrix { max, .. } => freq >= max.min(HOMOPLASMY_HF),
        }
    }
    fn homoplasmic_variants(&self, raw: &RawMatrix) -> BTreeSet<String> {
        match self {
            Self::FromVcf { map, .. } => map.iter()
                .filter(|(name, hf)| **hf >= f64::from(HOMOPLASMY_HF as f32) && parse_variant_name(name).is_some())
                .map(|(name, _)| name.clone()).collect(),
            Self::FromMatrix { .. } => raw.variants.iter().zip(&raw.data)
                .filter(|(_, row)| {
                    let (present, _, hf) = row_hf(row);
                    present >= MIN_PRESENCE && hf >= HOMOPLASMY_HF
                })
                .map(|(name, _)| name.clone()).collect(),
        }
    }

}

/// Alt and ref call counts of one matrix row, and the alt fraction over *covered* reads (0 if none).
pub(crate) fn row_hf(row: &[Option<u8>]) -> (usize, usize, f64) {
    let present = row.iter().filter(|c| **c == Some(1)).count();
    let absent = row.iter().filter(|c| **c == Some(0)).count();
    let covered = present + absent;
    let hf = if covered > 0 { present as f64 / covered as f64 } else { 0.0 };
    (present, absent, hf)
}

/// Parse every row of a Himito `.matrix.csv` into a [`RawMatrix`], applying no filter at all.
pub fn read_raw_matrix<R: std::io::Read>(reader: R) -> Result<RawMatrix> {
    let mut rdr = csv::Reader::from_reader(reader);
    let headers = rdr.headers()?.clone();
    let reads: Vec<String> = headers.iter().skip(1).map(String::from).collect();
    let mut seen = std::collections::HashSet::new();
    if let Some(dup) = reads.iter().find(|r| !seen.insert(r.as_str())) {
        bail!("Matrix CSV lists read '{dup}' more than once");
    }

    let mut variants: Vec<String> = Vec::new();
    let mut data: Vec<Vec<Option<u8>>> = Vec::new();
    let mut seen = std::collections::HashSet::new();

    for result in rdr.records() {
        let rec = result?;
        let name = rec[0].to_string();
        if !seen.insert(name.clone()) {
            bail!("Matrix CSV lists variant '{name}' more than once");
        }
        // A cell is empty (uncovered) or a non-negative integer count; anything else is a malformed matrix.
        let row = rec
            .iter()
            .skip(1)
            .zip(&reads)
            .map(|(v, read)| match v {
                "" => Ok(None),
                v => v.parse::<u32>().map(|n| Some(u8::from(n >= 1))).map_err(|_| {
                    anyhow::anyhow!("Matrix CSV cell '{v}' (variant {name}, read {read}) is neither empty nor a non-negative integer")
                }),
            })
            .collect::<Result<Vec<_>>>()?;
        variants.push(name);
        data.push(row);
    }

    Ok(RawMatrix { variants, reads, data })
}

/// Apply the prevalence and heteroplasmy filters to a [`RawMatrix`]; `tracts` names the collapsed tract-allele rows.
pub fn filter_matrix(raw: &RawMatrix, hf: &HfFilter, tracts: &[crate::tracts::Tract], include_non_snvs: bool) -> BinaryMatrix {
    let mut variants: Vec<String> = Vec::new();
    let mut data: Vec<Vec<Option<u8>>> = Vec::new();

    for (vid, row) in raw.variants.iter().zip(raw.data.iter()) {
        if !include_non_snvs && !is_snv(vid) {
            continue;
        }
        let (present, absent, freq) = row_hf(row);
        if present < MIN_PRESENCE || absent < MIN_ABSENCE || !hf.keeps(vid, freq, tracts) {
            continue;
        }
        variants.push(vid.clone());
        data.push(row.clone());
    }

    BinaryMatrix { variants, reads: raw.reads.clone(), data }
}

/// Whether this variant is a single-base A/C/G/T substitution.
fn is_snv(name: &str) -> bool {
    parse_variant_name(name).is_some_and(|(_, r, a)| {
        r.len() == 1 && a.len() == 1
            && r.bytes().chain(a.bytes()).all(|b| b"ACGT".contains(&b.to_ascii_uppercase()))
            && !r.eq_ignore_ascii_case(a)
    })
}

/// Collapse every known homopolymer tract in `raw` into sequence-level alleles.
pub fn collapse_tracts(raw: RawMatrix, tracts: &[crate::tracts::Tract]) -> RawMatrix {
    let spans = crate::scite::variant_spans(&raw.variants);
    let n_reads = raw.reads.len();

    // Rows inside each tract, with the edit they apply, in row order.
    let mut members: Vec<Vec<(usize, TractOp)>> = (0..tracts.len()).map(|_| Vec::new()).collect();
    let mut disabled = vec![false; tracts.len()];
    for (i, vid) in raw.variants.iter().enumerate() {
        let Some(t) = crate::tracts::containing_tract_in(tracts, &spans[i]) else {
            continue;
        };
        match tract_op(vid, &tracts[t]) {
            // A name that is not a plain SNV/insertion/deletion is treated like a straddling variant: it keeps its own row.
            ParsedOp::NotCollapsible => {}
            ParsedOp::RefMismatch => {
                if !disabled[t] {
                    warn!(
                        "[lineage] {} REF does not match the {} tract reference ({}); \
                         this is not rCRS, so the tract is left uncollapsed",
                        vid, tracts[t].name, tracts[t].ref_seq
                    );
                }
                disabled[t] = true;
            }
            ParsedOp::Op(op) => members[t].push((i, op)),
        }
    }

    // Per tract, the sequence each read carries over the tract.
    let mut collapsed: Vec<Option<String>> = Vec::new();
    let mut tract_rows: Vec<Vec<(String, Vec<Option<u8>>)>> =
        (0..tracts.len()).map(|_| Vec::new()).collect();
    for (t, tract) in tracts.iter().enumerate() {
        if disabled[t] || members[t].is_empty() {
            members[t].clear();
            continue;
        }
        let (mut n_partial, mut n_conflict) = (0usize, 0usize);
        collapsed.clear();
        for read in 0..n_reads {
            let mut missing = 0usize;
            let mut ops: Vec<&TractOp> = Vec::new();
            for (row, op) in &members[t] {
                match raw.data[*row][read] {
                    None => missing += 1,
                    Some(1) => ops.push(op),
                    _ => {}
                }
            }
            let seq = if missing > 0 {
                // A read uncovered everywhere in the tract loses nothing new; only partial coverage is counted.
                n_partial += usize::from(missing < members[t].len());
                None
            } else {
                let seq = apply_tract_ops(tract.ref_seq, &ops);
                n_conflict += usize::from(seq.is_none());
                seq
            };
            collapsed.push(seq);
        }

        // One row per distinct non-reference sequence, sorted by that sequence.
        let alts: std::collections::BTreeSet<&String> = collapsed
            .iter()
            .flatten()
            .filter(|s| s.as_str() != tract.ref_seq)
            .collect();
        tract_rows[t] = alts
            .iter()
            .map(|alt| {
                let row = collapsed
                    .iter()
                    .map(|s| s.as_ref().map(|s| u8::from(s == *alt)))
                    .collect();
                (crate::tracts::tract_allele_name(tract, alt), row)
            })
            .collect();

        info!(
            "[lineage] Tract {} ({}-{}): {} row(s) collapsed into {} allele(s); \
             {} read(s) set to missing for partial coverage, {} for conflicting calls.",
            tract.name,
            tract.start,
            tract.end,
            members[t].len(),
            tract_rows[t].len(),
            n_partial,
            n_conflict
        );
        if n_conflict > 0 {
            warn!(
                "[lineage] Tract {}: {} read(s) carry calls that cannot be applied together \
                 (overlapping deletions, two insertions at one base, or contradictory \
                 substitutions) and were set to missing.",
                tract.name, n_conflict
            );
        }
    }

    // Reassemble in input order, putting each tract's alleles where its first row was.
    let owner: HashMap<usize, usize> = members
        .iter()
        .enumerate()
        .flat_map(|(t, rows)| rows.iter().map(move |(row, _)| (*row, t)))
        .collect();
    let mut variants = Vec::with_capacity(raw.variants.len());
    let mut data = Vec::with_capacity(raw.data.len());
    for (i, (vid, row)) in raw.variants.into_iter().zip(raw.data).enumerate() {
        match owner.get(&i) {
            Some(&t) if members[t][0].0 == i => {
                for (name, cells) in std::mem::take(&mut tract_rows[t]) {
                    variants.push(name);
                    data.push(cells);
                }
            }
            Some(_) => {}
            None => {
                variants.push(vid);
                data.push(row);
            }
        }
    }

    RawMatrix { variants, reads: raw.reads, data }
}

/// One edit a carried variant applies to a tract's reference sequence.
enum TractOp {
    /// Replace the base at `offset`.
    Sub { offset: usize, base: u8 },
    /// Insert `seq` after `offset`.
    Ins { offset: usize, seq: Vec<u8> },
    /// Delete `len` bases starting at `offset` (the base after the anchor).
    Del { offset: usize, len: usize },
}

/// What a variant name means for a tract.
enum ParsedOp {
    Op(TractOp),
    /// Not a plain SNV, insertion or deletion — left as its own row.
    NotCollapsible,
    /// The REF spelled in the name is not what the tract reference has there.
    RefMismatch,
}

/// Split `m.<pos><ref>><alt>` into its three fields, requiring both alleles to be plain base strings.
fn parse_variant_name(variant: &str) -> Option<(u64, &str, &str)> {
    let rest = variant.strip_prefix("m.")?;
    let digits_len = rest.chars().take_while(|c| c.is_ascii_digit()).count();
    let pos = rest[..digits_len].parse::<u64>().ok()?;
    let (ref_allele, alt_allele) = rest[digits_len..].split_once('>')?;
    let bases = |a: &str| !a.is_empty() && a.bytes().all(|b| b.is_ascii_alphabetic());
    (bases(ref_allele) && bases(alt_allele)).then_some((pos, ref_allele, alt_allele))
}

/// Turn one in-tract variant name into the edit it applies to `tract.ref_seq`.
fn tract_op(variant: &str, tract: &crate::tracts::Tract) -> ParsedOp {
    let Some((pos, ref_allele, alt_allele)) = parse_variant_name(variant) else {
        return ParsedOp::NotCollapsible;
    };
    // `containing_tract_in` already placed the whole REF span inside the tract.
    let offset = (pos - tract.start) as usize;
    let (r, a) = (ref_allele.as_bytes(), alt_allele.as_bytes());
    if !tract.ref_seq.as_bytes()[offset..offset + r.len()].eq_ignore_ascii_case(r) {
        return ParsedOp::RefMismatch;
    }

    if r.len() == 1 && a.len() == 1 {
        ParsedOp::Op(TractOp::Sub { offset, base: a[0].to_ascii_uppercase() })
    } else if r.len() == 1 && a.len() > 1 && a[0].eq_ignore_ascii_case(&r[0]) {
        ParsedOp::Op(TractOp::Ins {
            offset,
            seq: a[1..].to_ascii_uppercase(),
        })
    } else if a.len() == 1 && r.len() > 1 && r[0].eq_ignore_ascii_case(&a[0]) {
        // The anchor is kept; the bases after it go away.
        ParsedOp::Op(TractOp::Del { offset: offset + 1, len: r.len() - 1 })
    } else {
        ParsedOp::NotCollapsible
    }
}

/// Apply every operation a read carries to `ref_seq` in one left-to-right walk.
fn apply_tract_ops(ref_seq: &str, ops: &[&TractOp]) -> Option<String> {
    let bases = ref_seq.as_bytes();
    let n = bases.len();
    let mut sub: Vec<Option<u8>> = vec![None; n];
    let mut ins: Vec<Option<&[u8]>> = vec![None; n];
    let mut del = vec![false; n];

    for op in ops {
        match op {
            TractOp::Sub { offset, base } => {
                // Two *different* substitutions at one offset contradict; the same one twice is just a duplicated row.
                if sub[*offset].is_some_and(|b| b != *base) {
                    return None;
                }
                sub[*offset] = Some(*base);
            }
            TractOp::Ins { offset, seq } => {
                if ins[*offset].is_some() {
                    return None;
                }
                ins[*offset] = Some(seq);
            }
            TractOp::Del { offset, len } => {
                for o in *offset..(*offset + *len) {
                    if o >= n || del[o] {
                        return None;
                    }
                    del[o] = true;
                }
            }
        }
    }
    // A deletion that swallows a substituted base is a contradiction too.
    if (0..n).any(|o| del[o] && sub[o].is_some()) {
        return None;
    }

    let mut out: Vec<u8> = Vec::with_capacity(n + 4);
    for o in 0..n {
        if !del[o] {
            out.push(sub[o].unwrap_or(bases[o]));
        }
        if let Some(seq) = ins[o] {
            out.extend_from_slice(seq);
        }
    }
    String::from_utf8(out).ok()
}

/// Collapse reads with identical binary profiles into unique haplotypes backed by at least `MIN_READS` reads.
/// Haplotypes are sorted by ascending mutation count (number of 1-bits), then lexicographically by
/// profile, so that the all-zero haplotype (if present) is always `H0000`.
pub fn deduplicate(matrix: &BinaryMatrix) -> HaplotypeMatrix {
    deduplicate_with_min_reads(matrix, MIN_READS)
}

/// Every cleaned read contributes to one haplotype, including singleton profiles.
pub fn deduplicate_all(matrix: &BinaryMatrix) -> HaplotypeMatrix {
    deduplicate_with_min_reads(matrix, 1)
}

fn deduplicate_with_min_reads(matrix: &BinaryMatrix, min_reads: usize) -> HaplotypeMatrix {
    let n_reads    = matrix.reads.len();
    let n_variants = matrix.variants.len();

    // profile (per-read, across variants) → list of read indices
    let mut profile_map: HashMap<Vec<Option<u8>>, Vec<usize>> = HashMap::new();

    for read_idx in 0..n_reads {
        let profile: Vec<Option<u8>> = (0..n_variants)
            .map(|v| matrix.data[v][read_idx])
            .collect();
        profile_map.entry(profile).or_default().push(read_idx);
    }

    let mut haplotypes: Vec<Haplotype> = profile_map
        .into_iter()
        .map(|(profile, indices)| {
            let reads = indices.iter().map(|&r| matrix.reads[r].clone()).collect();
            let count = indices.len();
            Haplotype {
                id: String::new(), // assigned after sort
                profile,
                reads,
                count,
            }
        })
        .collect();
    haplotypes.retain(|h| h.count >= min_reads);
    // Deterministic ordering: fewest mutations first, then lexicographic profile
    haplotypes.sort_by(|a, b| {
        let ma: usize = a.profile.iter().filter_map(|&x| x).map(usize::from).sum();
        let mb: usize = b.profile.iter().filter_map(|&x| x).map(usize::from).sum();
        ma.cmp(&mb).then_with(|| a.profile.cmp(&b.profile))
    });

    for (i, h) in haplotypes.iter_mut().enumerate() {
        h.id = format!("H{i:04}");
    }

    HaplotypeMatrix {
        variants: matrix.variants.clone(),
        haplotypes,
    }
}


/// Run the four-gamete test on every pair of variants.
pub fn four_gamete_test(matrix: &HaplotypeMatrix) -> Vec<(String, String)> {
    let n_var = matrix.variants.len();
    let profiles: Vec<&Vec<Option<u8>>> =
        matrix.haplotypes.iter().map(|h| &h.profile).collect();
    let mut violations = Vec::new();

    for i in 0..n_var {
        for j in (i + 1)..n_var {
            let mut seen = [false; 4]; // index = a*2 + b for states a,b ∈ {0,1}
            for profile in &profiles {
                // A haplotype only informs the pair if it covers BOTH sites; missing calls are excluded rather than read as ref.
                if let (Some(a), Some(b)) = (profile[i], profile[j]) {
                    let idx = (a * 2 + b) as usize;
                    seen[idx] = true;
                    if seen.iter().all(|&s| s) {
                        break;
                    }
                }
            }
            if seen.iter().all(|&s| s) {
                violations.push((
                    matrix.variants[i].clone(),
                    matrix.variants[j].clone(),
                ));
            }
        }
    }

    violations
}

pub fn write_haplotype_map(hap_matrix: &HaplotypeMatrix, path: &str) -> Result<()> {
    let mut w = BufWriter::new(
        File::create(path).with_context(|| format!("Cannot create {path}"))?,
    );
    writeln!(w, "haplotype_id\tn_mutations\tn_reads\tread_name\tvariants")?;
    for hap in &hap_matrix.haplotypes {
        let variants: Vec<_> = hap_matrix.variants.iter().zip(&hap.profile)
            .filter_map(|(name, &call)| (call == Some(1)).then_some(name.as_str()))
            .collect();
        let readlist = hap.reads.join(",");
        assert_eq!(hap.count, hap.reads.len());
        writeln!(w, "{}\t{}\t{}\t{readlist}\t{}", hap.id, variants.len(), hap.count, variants.join(","))?;

    }
    // Always represent the ancestral haplotype (the tree root: no heteroplasmic variants).
    let has_ancestral = hap_matrix
        .haplotypes
        .iter()
        .any(|h| !h.profile.iter().any(|&b| b == Some(1)));
    if !has_ancestral {
        writeln!(w, "Hroot\t0\t0\t\t")?;
    }
    Ok(())
}


/// SCITE (fp, fn) rates: explicit values verbatim (0 included), else the data type's preset.
pub fn resolve_error_rates(
    data_type: &str,
    fp_rate: Option<f64>,
    fn_rate: Option<f64>,
) -> (f64, f64) {
    // Every non-PacBio type uses the ONT preset.
    let default_fn = if data_type == "pacbio" { 0.05 } else { 0.02 };
    (fp_rate.unwrap_or(0.005), fn_rate.unwrap_or(default_fn))
}

/// HP-tract (fp, fn) rates: explicit values verbatim (0 included), else twice the global rates capped at 0.5.
pub fn resolve_hp_rates(
    fp_rate: f64,
    fn_rate: f64,
    hp_fp_rate: Option<f64>,
    hp_fn_rate: Option<f64>,
) -> (f64, f64) {
    (
        hp_fp_rate.unwrap_or((2.0 * fp_rate).min(0.5)),
        hp_fn_rate.unwrap_or((2.0 * fn_rate).min(0.5)),
    )
}

pub fn start(
    matrix_file: &str,
    vcf_file: Option<&str>,
    min_hf: f64,
    max_hf: f64,
    fp_rate: f64,
    fn_rate: f64,
    hp_rates: (f64, f64),
    tracts: &[crate::tracts::Tract],
    include_non_snvs: bool,
    mcmc_iterations: usize,
    mcmc_chains: usize,
    debug: bool,
    output_prefix: &str,
) -> Result<()> {
    info!("Starting lineage analysis...");
    info!("SCITE fp={fp_rate}, fn={fn_rate}, hp_fp={}, hp_fn={}", hp_rates.0, hp_rates.1);

    // ── Step 1: decide how HF is judged, then filter the binary matrix ────────
    let (hf, reference_name) = match vcf_file {
        Some(path) => {
            info!("[1/4] Parsing VCF: {}", path);
            let (map, reference_name) = parse_vcf(path)?;
            (HfFilter::FromVcf { map, min: min_hf, max: max_hf }, reference_name)
        }
        None => {
            info!("[1/4] No VCF provided; HF recomputed from the matrix itself.");
            (HfFilter::FromMatrix { min: min_hf, max: max_hf }, None)
        }
    };

    info!("[1/4] Loading and filtering matrix: {}", matrix_file);
    let raw = read_sample_matrix(matrix_file, reference_name.as_deref())?;
    run(raw, hf, fp_rate, fn_rate, hp_rates, tracts, include_non_snvs, mcmc_iterations, mcmc_chains, debug, output_prefix)
}

/// Read one sample's matrix CSV and drop the synthetic reference molecule, if present.
fn read_sample_matrix(matrix_file: &str, reference_name: Option<&str>) -> Result<RawMatrix> {
    let mut raw = read_raw_matrix(
        File::open(matrix_file)
            .with_context(|| format!("Cannot read matrix CSV: {matrix_file}"))?,
    )?;
    // Older caller outputs can contain the reference path as a synthetic molecule.
    let reference_name = reference_name.unwrap_or("chrM");
    if let Some(column) = raw.reads.iter().position(|read| read == reference_name || read == "chrM") {
        raw.reads.remove(column);
        for row in &mut raw.data {
            row.remove(column);
        }
    }
    Ok(raw)
}

/// One sample of a multi-sample run: its matrix and, with a VCF, the PASS alleles it contributes.
pub struct SampleMatrix {
    pub name: String,
    pub raw: RawMatrix,
    /// `None` without a VCF: every matrix row is contributed.
    pub pass: Option<BTreeSet<String>>,
}

/// Keep `target` randomly chosen reads (in their original order); a no-op when the sample has no more than that.
pub fn downsample_reads(raw: &mut RawMatrix, target: usize, seed: u64) {
    use rand::SeedableRng;
    let n = raw.reads.len();
    if n <= target {
        return;
    }
    let mut rng = rand::rngs::StdRng::seed_from_u64(seed);
    let mut keep = rand::seq::index::sample(&mut rng, n, target).into_vec();
    keep.sort_unstable();
    raw.reads = keep.iter().map(|&i| std::mem::take(&mut raw.reads[i])).collect();
    for row in &mut raw.data {
        *row = keep.iter().map(|&i| row[i]).collect();
    }
}

/// Merge per-sample matrices over the union of the alleles each sample contributes, in genome order.
/// Reads are renamed `<sample>:<read>`.
///
/// A sample that has a row for a union allele keeps its own calls (PASS there or not). Where it has
/// no row, the allele was never called in that sample, so a read is set to reference when the
/// sample's nearest rows on both sides (circularly) cover it, and left missing otherwise. Leaving
/// every such cell missing would give two samples' private alleles no co-covering read, and
/// mutually exclusive lineages could then nest.
pub fn merge_samples(samples: &[SampleMatrix]) -> RawMatrix {
    let position = |name: &str| parse_variant_name(name).map_or(u64::MAX, |(pos, _, _)| pos);

    let mut union: BTreeSet<(u64, &str)> = BTreeSet::new();
    for sample in samples {
        for name in &sample.raw.variants {
            if sample.pass.as_ref().is_none_or(|pass| pass.contains(name)) {
                union.insert((position(name), name));
            }
        }
    }

    let n_reads: usize = samples.iter().map(|s| s.raw.reads.len()).sum();
    let mut data: Vec<Vec<Option<u8>>> = (0..union.len()).map(|_| Vec::with_capacity(n_reads)).collect();
    let mut reads = Vec::with_capacity(n_reads);
    for sample in samples {
        reads.extend(sample.raw.reads.iter().map(|read| format!("{}:{read}", sample.name)));
        let row_of: HashMap<&str, usize> =
            sample.raw.variants.iter().map(String::as_str).zip(0..).collect();
        // The sample's own rows in genome order: where a read's coverage is known.
        let mut by_pos: Vec<(u64, usize)> = sample.raw.variants.iter().enumerate()
            .filter_map(|(i, name)| parse_variant_name(name).map(|(pos, _, _)| (pos, i)))
            .collect();
        by_pos.sort_unstable();
        let (mut n_filled, mut n_missing) = (0usize, 0usize);
        for (out, &(pos, name)) in data.iter_mut().zip(&union) {
            if let Some(&row) = row_of.get(name) {
                out.extend_from_slice(&sample.raw.data[row]);
                continue;
            }
            if by_pos.is_empty() || pos == u64::MAX {
                out.extend(std::iter::repeat_n(None, sample.raw.reads.len()));
                n_missing += sample.raw.reads.len();
                continue;
            }
            // Nearest rows at or before / at or after `pos`, wrapping around the circular genome.
            let after = by_pos.partition_point(|&(p, _)| p < pos);
            let before = by_pos.partition_point(|&(p, _)| p <= pos);
            let left = &sample.raw.data[by_pos[before.checked_sub(1).unwrap_or(by_pos.len() - 1)].1];
            let right = &sample.raw.data[by_pos[after % by_pos.len()].1];
            for (l, r) in left.iter().zip(right) {
                let spanned = l.is_some() && r.is_some();
                n_filled += usize::from(spanned);
                n_missing += usize::from(!spanned);
                out.push(spanned.then_some(0));
            }
        }
        info!(
            "[lineage] {}: {} read(s), {} of {} union variant(s) in its matrix;              absent cells: {} set to reference, {} left missing",
            sample.name, sample.raw.reads.len(),
            union.iter().filter(|(_, name)| row_of.contains_key(name)).count(), union.len(),
            n_filled, n_missing
        );
    }

    RawMatrix { variants: union.into_iter().map(|(_, name)| name.to_string()).collect(), reads, data }
}

/// Write a [`RawMatrix`] in the Himito `.matrix.csv` layout (empty cell = uncovered).
fn write_raw_matrix(raw: &RawMatrix, path: &str) -> Result<()> {
    let mut w = BufWriter::new(File::create(path).with_context(|| format!("Cannot create {path}"))?);
    writeln!(w, ",{}", raw.reads.join(","))?;
    for (name, row) in raw.variants.iter().zip(&raw.data) {
        let cells: Vec<String> = row.iter().map(|c| c.map_or(String::new(), |v| v.to_string())).collect();
        writeln!(w, "{name},{}", cells.join(","))?;
    }
    Ok(())
}

/// Joint lineage of several samples (e.g. a trio): each matrix is restricted to its VCF's PASS
/// alleles (when VCFs are given), downsampled to the smallest sample's read count unless
/// `downsample_seed` is `None`, and merged; heteroplasmy is then judged on the merged matrix.
pub fn start_multi(
    matrix_files: &[&str],
    vcf_files: &[&str],
    sample_names: &[String],
    downsample_seed: Option<u64>,
    min_hf: f64,
    max_hf: f64,
    fp_rate: f64,
    fn_rate: f64,
    hp_rates: (f64, f64),
    tracts: &[crate::tracts::Tract],
    include_non_snvs: bool,
    mcmc_iterations: usize,
    mcmc_chains: usize,
    debug: bool,
    output_prefix: &str,
) -> Result<()> {
    if sample_names.len() != matrix_files.len() {
        bail!("{} matrix file(s) but {} sample name(s); give one --sample-names entry per matrix",
            matrix_files.len(), sample_names.len());
    }
    if !vcf_files.is_empty() && vcf_files.len() != matrix_files.len() {
        bail!("{} matrix file(s) but {} VCF(s); give one VCF per matrix, in the same order, or none",
            matrix_files.len(), vcf_files.len());
    }
    let mut seen = std::collections::HashSet::new();
    if let Some(dup) = sample_names.iter().find(|name| !seen.insert(name.as_str())) {
        bail!("Sample name '{dup}' is given more than once");
    }
    info!("Starting multi-sample lineage analysis of {} samples...", matrix_files.len());

    let mut samples = Vec::with_capacity(matrix_files.len());
    for (i, (matrix_file, name)) in matrix_files.iter().zip(sample_names).enumerate() {
        let (pass, reference_name) = match vcf_files.get(i) {
            Some(path) => {
                let (map, reference_name) = parse_vcf(path)?;
                (Some(map.into_keys().collect::<BTreeSet<_>>()), reference_name)
            }
            None => (None, None),
        };
        let raw = read_sample_matrix(matrix_file, reference_name.as_deref())?;
        info!("[1/4] {name}: {} read(s), {} variant(s) from {matrix_file}", raw.reads.len(), raw.variants.len());
        samples.push(SampleMatrix { name: name.clone(), raw, pass });
    }

    if let Some(seed) = downsample_seed {
        let target = samples.iter().map(|s| s.raw.reads.len()).min().unwrap_or(0);
        if target == 0 {
            bail!("A sample has no reads; cannot balance read counts");
        }
        for (i, sample) in samples.iter_mut().enumerate() {
            let before = sample.raw.reads.len();
            downsample_reads(&mut sample.raw, target, seed.wrapping_add(i as u64));
            info!("[1/4] {}: downsampled {before} -> {} read(s)", sample.name, sample.raw.reads.len());
        }
    }

    let raw = merge_samples(&samples);
    write_raw_matrix(&raw, &format!("{output_prefix}.merged.matrix.csv"))?;
    info!("[1/4] Merged matrix: {} variant(s) x {} read(s); HF recomputed from it.", raw.variants.len(), raw.reads.len());
    let hf = HfFilter::FromMatrix { min: min_hf, max: max_hf };
    run(raw, hf, fp_rate, fn_rate, hp_rates, tracts, include_non_snvs, mcmc_iterations, mcmc_chains, debug, output_prefix)
}

/// Filter `raw`, infer the tree and write every output.
fn run(
    raw: RawMatrix,
    hf: HfFilter,
    fp_rate: f64,
    fn_rate: f64,
    hp_rates: (f64, f64),
    tracts: &[crate::tracts::Tract],
    include_non_snvs: bool,
    mcmc_iterations: usize,
    mcmc_chains: usize,
    debug: bool,
    output_prefix: &str,
) -> Result<()> {
    let homoplasmic = hf.homoplasmic_variants(&raw);
    // Only copy the full matrix when constructing collapsed tract alleles.
    let collapsed;
    let analysis_raw = if include_non_snvs && !tracts.is_empty() {
        collapsed = collapse_tracts(raw.clone(), tracts);
        &collapsed
    } else {
        &raw
    };
    let mut binary = filter_matrix(analysis_raw, &hf, tracts, include_non_snvs);
    // Without tract collapse, calls inside the poly-C tracts are too sparse to place on a tree:
    // a single read can nest another variant under one, and cleaning then copies it to every carrier.
    let poly_c = if tracts.is_empty() { drop_poly_c_rows(&mut binary) } else { BTreeSet::new() };
    if !poly_c.is_empty() {
        info!("[lineage] {} poly-C tract variant(s) left out of the tree", poly_c.len());
    }
    info!("[lineage] {} informative and {} homoplasmic variant(s)", binary.variants.len(), homoplasmic.len());

    let out = crate::scite::run_scite_pipeline(
        &binary,
        fp_rate,
        fn_rate,
        hp_rates,
        mcmc_iterations,
        mcmc_chains,
        debug,
        output_prefix,
    )?;

    let mut cleaned = out.cleaned;
    let mut included: BTreeSet<_> = cleaned.variants.iter().cloned().collect();
    // Eligible rows the model did not use stay in the export as all-reference placeholders,
    // whether or not any other variant was informative. A row above the HF ceiling is mostly
    // alt, so it is left out rather than written as reference.
    for (name, row) in analysis_raw.variants.iter().zip(&analysis_raw.data) {
        if hf.admits_export(name) && (include_non_snvs || is_snv(name))
            && !homoplasmic.contains(name) && !hf.above_ceiling(name, row_hf(row).2, tracts)
            && !poly_c.contains(name)
            && included.insert(name.clone())
        {
            cleaned.variants.push(name.clone());
            cleaned.data.push(vec![0; cleaned.reads.len()]);
        }
    }
    for name in &homoplasmic {
        if (include_non_snvs || is_snv(name)) && included.insert(name.clone()) {
            cleaned.variants.push(name.clone());
            cleaned.data.push(vec![1; cleaned.reads.len()]);
        }
    }

    let mut tract_derived = BTreeSet::new();
    if include_non_snvs {
        crate::scite::write_cleaned_matrix(
            &cleaned,
            &format!("{output_prefix}.cleaned_matrix_including_non_snvs.csv"),
        )?;
        // Tract collapse folded in-tract SNVs into tract alleles; give them back to the SNV matrix.
        let derived = tract_snv_rows(&raw, analysis_raw, &cleaned, tracts, |name| {
            hf.admits_export(name) && !homoplasmic.contains(name)
        });
        (cleaned.variants, cleaned.data) = cleaned.variants.into_iter().zip(cleaned.data)
            .filter(|(name, _)| is_snv(name) && hf.admits_export(name))
            .unzip();
        for (name, row) in derived {
            tract_derived.insert(name.clone());
            cleaned.variants.push(name);
            cleaned.data.push(row);
        }
    }
    crate::scite::write_cleaned_matrix(&cleaned, &format!("{output_prefix}.cleaned_matrix_all_variants.csv"))?;
    crate::lineage_report::write_imputation_summary(
        &raw, &binary, &cleaned, &homoplasmic, &tract_derived, &out.rates, out.log_likelihood,
        &format!("{output_prefix}.imputation_summary.json"),
    )?;
    write_haplotype_map(&out.cleaned_haplotypes, &format!("{output_prefix}.cleaned_haplotype_map.tsv"))
}

/// Remove the rows of `binary` that overlap a poly-C tract, returning their names. They are left
/// out of the export too: an all-reference placeholder would misstate a variant many reads carry.
fn drop_poly_c_rows(binary: &mut BinaryMatrix) -> BTreeSet<String> {
    let mut dropped = BTreeSet::new();
    let (variants, data) = std::mem::take(&mut binary.variants)
        .into_iter()
        .zip(std::mem::take(&mut binary.data))
        .filter(|(name, _)| !crate::tracts::in_poly_c_tract(name) || !dropped.insert(name.clone()))
        .unzip();
    (binary.variants, binary.data) = (variants, data);
    dropped
}

/// Cleaned rows for the SNVs that tract collapse folded into tract alleles (`raw` rows missing from
/// `collapsed`). A read carries the SNV when its cleaned tract allele is one whose observed carriers
/// mostly had that SNV called.
fn tract_snv_rows(
    raw: &RawMatrix,
    collapsed: &RawMatrix,
    cleaned: &crate::scite::CleanedMatrix,
    tracts: &[crate::tracts::Tract],
    eligible: impl Fn(&str) -> bool,
) -> Vec<(String, Vec<u8>)> {
    if tracts.is_empty() {
        return Vec::new();
    }
    let kept: std::collections::HashSet<&str> = collapsed.variants.iter().map(String::as_str).collect();
    let collapsed_row: HashMap<&str, &Vec<Option<u8>>> =
        collapsed.variants.iter().map(String::as_str).zip(&collapsed.data).collect();
    let mut rows = Vec::new();
    for (name, snv_calls) in raw.variants.iter().zip(&raw.data) {
        if kept.contains(name.as_str()) || !is_snv(name) || !eligible(name) {
            continue;
        }
        let Some((pos, _, _)) = parse_variant_name(name) else { continue };
        let Some(tract) = tracts.iter().find(|t| (t.start..=t.end).contains(&pos)) else { continue };
        let prefix = crate::tracts::tract_allele_name(tract, "");
        let mut row = vec![0u8; cleaned.reads.len()];
        for (allele, allele_cleaned) in cleaned.variants.iter().zip(&cleaned.data) {
            let Some(observed) = collapsed_row.get(allele.as_str()).filter(|_| allele.starts_with(&prefix)) else {
                continue;
            };
            let carriers = observed.iter().filter(|c| **c == Some(1)).count();
            let with_snv = observed.iter().zip(snv_calls)
                .filter(|(a, s)| **a == Some(1) && **s == Some(1)).count();
            if 2 * with_snv > carriers {
                for (out, &call) in row.iter_mut().zip(allele_cleaned) {
                    *out |= call;
                }
            }
        }
        rows.push((name.clone(), row));
    }
    rows
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tracts::KNOWN_TRACTS;
    use std::io::Cursor;
    use std::path::Path;

    /// `1` = alt, `0` = ref, `.` = uncovered.
    fn cells(spec: &str) -> Vec<Option<u8>> {
        spec.chars()
            .map(|c| match c {
                '1' => Some(1),
                '0' => Some(0),
                '.' => None,
                other => panic!("bad cell {other:?}"),
            })
            .collect()
    }

    fn hap(id: &str, profile: &str, count: usize) -> Haplotype {
        Haplotype { id: id.to_string(), profile: cells(profile), reads: vec![], count }
    }

    /// Haplotypes over variants `v0, v1, …`.
    fn haps(haplotypes: Vec<Haplotype>) -> HaplotypeMatrix {
        let n = haplotypes[0].profile.len();
        HaplotypeMatrix { variants: (0..n).map(|i| format!("v{i}")).collect(), haplotypes }
    }

    /// An `HfFilter::FromVcf` holding exactly `names`.
    fn from_vcf(names: &[&str]) -> HfFilter {
        HfFilter::FromVcf { map: names.iter().map(|n| (n.to_string(), 0.5)).collect(), min: 0.0, max: 1.0 }
    }

    /// Parse `csv` and filter it without tract collapse.
    fn filter_from_csv(csv: &str, hf: &HfFilter) -> BinaryMatrix {
        filter_matrix(&read_raw_matrix(Cursor::new(csv)).unwrap(), hf, &[], true)
    }

    /// Write a one-sample chrM VCF with HF in FORMAT to the temp dir.
    fn write_vcf(name: &str, extra_header: &str, records: &str) -> std::path::PathBuf {
        let path = std::env::temp_dir().join(name);
        std::fs::write(
            &path,
            format!(
                "##fileformat=VCFv4.2\n##contig=<ID=chrM,length=16569>\n{extra_header}\
                 ##FORMAT=<ID=HF,Number=A,Type=Float,Description=\"Heteroplasmic fraction\">\n\
                 #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n{records}"
            ),
        )
        .unwrap();
        path
    }

    #[test]
    fn pick_outgroup_prefers_a_covered_ancestor_and_keeps_the_earlier_on_ties() {
        let pick = |hs: Vec<Haplotype>| pick_outgroup(&haps(hs)).map(|h| h.id.clone());
        assert_eq!(pick(vec![hap("H0", "..", 1), hap("H1", "00", 5), hap("H2", "11", 5)]), Some("H1".into()));
        // An ancestor without coverage is no outgroup.
        assert_eq!(pick(vec![hap("H0", "..", 1), hap("H1", "11", 5)]), None);
        assert_eq!(pick(vec![hap("H0", "00", 5), hap("H1", "00", 5), hap("H2", "11", 5)]), Some("H0".into()));
    }

    #[test]
    fn resolve_error_rates_uses_presets_unless_overridden() {
        assert_eq!(resolve_error_rates("pacbio", None, None), (0.005, 0.05));
        for ont in ["ont-r9", "ont-r10", "ont-denoised"] {
            assert_eq!(resolve_error_rates(ont, None, None), (0.005, 0.02));
        }
        // Each side overrides independently; 0 is a real choice, not "unset".
        assert_eq!(resolve_error_rates("pacbio", Some(0.02), None), (0.02, 0.05));
        assert_eq!(resolve_error_rates("pacbio", None, Some(0.2)), (0.005, 0.2));
        assert_eq!(resolve_error_rates("ont-r10", Some(0.0), Some(0.0)), (0.0, 0.0));
    }

    #[test]
    fn resolve_hp_rates_defaults_to_twice_the_global_rate_capped_at_half() {
        assert_eq!(resolve_hp_rates(0.005, 0.05, None, None), (0.01, 0.1));
        assert_eq!(resolve_hp_rates(0.4, 0.01, None, None), (0.5, 0.02));
        // An explicit flag is used verbatim, including a value above the cap and 0.
        assert_eq!(resolve_hp_rates(0.005, 0.05, Some(0.9), None), (0.9, 0.1));
        assert_eq!(resolve_hp_rates(0.005, 0.05, None, Some(0.0)), (0.01, 0.0));
    }

    #[test]
    fn filter_matrix_preserves_missing_values() {
        let csv = "variant,r1,r2,r3,r4\nm.100A>G,1,1,0,\nm.200C>T,0,1,1,1\n";
        let matrix = filter_from_csv(csv, &from_vcf(&["m.100A>G", "m.200C>T"]));
        assert_eq!(matrix.variants, vec!["m.100A>G", "m.200C>T"]);
        assert_eq!(matrix.reads, vec!["r1", "r2", "r3", "r4"]);
        assert_eq!(matrix.data, vec![cells("110."), cells("0111")]);
    }

    #[test]
    fn prevalence_filter_does_not_count_missing_as_absent() {
        // Two alt calls and no explicit ref call: fails MIN_ABSENCE.
        let matrix = filter_from_csv("variant,r1,r2,r3\nm.100A>G,1,1,\n", &from_vcf(&["m.100A>G"]));
        assert!(matrix.variants.is_empty());
    }

    #[test]
    fn matrix_frequency_filter_matches_the_vcf_filter() {
        // HF over covered reads: 0.50, 0.25, 0.90, 0.20 against [0.25, 0.85).
        // m.200C>T passes only because uncovered reads stay out of the denominator (2/8, not 2/10).
        let csv = "variant,r1,r2,r3,r4,r5,r6,r7,r8,r9,r10\n\
                   m.100A>G,1,1,1,0,0,0,,,,\n\
                   m.200C>T,1,1,0,0,0,0,0,0,,\n\
                   m.300G>A,1,1,1,1,1,1,1,1,1,0\n\
                   m.400T>C,1,1,0,0,0,0,0,0,0,0\n";
        let with_vcf = filter_from_csv(csv, &from_vcf(&["m.100A>G", "m.200C>T"]));
        let without_vcf = filter_from_csv(csv, &HfFilter::FromMatrix { min: 0.25, max: 0.85 });
        assert_eq!(without_vcf.variants, vec!["m.100A>G", "m.200C>T"]);
        assert_eq!(with_vcf.variants, without_vcf.variants);
        assert_eq!(with_vcf.data, without_vcf.data);
    }

    #[test]
    fn a_vcf_matching_no_variants_keeps_nothing() {
        let kept = filter_from_csv("variant,r1,r2,r3\nm.100A>G,1,1,0\n", &from_vcf(&[]));
        assert!(kept.variants.is_empty(), "{:?}", kept.variants);
    }

    #[test]
    fn deduplicate_treats_different_missing_patterns_as_different_haplotypes() {
        let matrix = BinaryMatrix {
            variants: vec!["m.100A>G".to_string()],
            reads: (1..=6).map(|r| format!("r{r}")).collect(),
            // Every read is "ref-or-missing" if you ignore the distinction; three per group clear `MIN_READS`.
            data: vec![cells("000...")],
        };
        assert_eq!(deduplicate(&matrix).haplotypes.len(), 2);
    }

    #[test]
    fn write_haplotype_map_adds_a_synthetic_root_only_without_an_ancestral_haplotype() {
        let path = std::env::temp_dir().join("himito_test_hapmap.tsv");
        for (profile, rows) in [("1", "H0000\t1\t2\tr1,r2\tm.100A>G\nHroot\t0\t0\t\t\n"), ("0", "H0000\t0\t2\tr1,r2\t\n")] {
            let hap_matrix = HaplotypeMatrix {
                variants: vec!["m.100A>G".to_string()],
                haplotypes: vec![Haplotype {
                    id: "H0000".to_string(),
                    profile: cells(profile),
                    reads: vec!["r1".to_string(), "r2".to_string()],
                    count: 2,
                }],
            };
            write_haplotype_map(&hap_matrix, path.to_str().unwrap()).unwrap();
            assert_eq!(
                std::fs::read_to_string(&path).unwrap(),
                format!("haplotype_id\tn_mutations\tn_reads\tread_name\tvariants\n{rows}")
            );
        }
        std::fs::remove_file(&path).ok();
    }

    #[test]
    fn hamming_distance_matrix_normalizes_by_jointly_covered_sites_only() {
        // Jointly covered sites are v0 and v1; they differ at v1.
        let dist = hamming_distance_matrix(&haps(vec![hap("H0", "10.", 1), hap("H1", "111", 1)]));
        assert_eq!(dist.data, vec![vec![0.0, 0.5], vec![0.5, 0.0]]);
    }

    #[test]
    fn hamming_distance_matrix_fills_uncovered_pairs_with_the_mean_distance() {
        // H0/H1 share no covered site; the other pairs are at 1.0 and 0.0.
        let dist = hamming_distance_matrix(&haps(vec![hap("H0", "1.", 1), hap("H1", ".1", 1), hap("H2", "01", 1)]));
        assert_eq!(dist.data, vec![vec![0.0, 0.5, 1.0], vec![0.5, 0.0, 0.0], vec![1.0, 0.0, 0.0]]);
        // With no finite distance at all, the fill is 0.
        let dist = hamming_distance_matrix(&haps(vec![hap("H0", "1.", 1), hap("H1", ".1", 1)]));
        assert_eq!(dist.data, vec![vec![0.0, 0.0], vec![0.0, 0.0]]);
    }

    #[test]
    fn four_gamete_test_needs_all_four_gametes_observed() {
        let gametes = |first: &str| haps(vec![hap("H0", first, 1), hap("H1", "01", 1), hap("H2", "10", 1), hap("H3", "11", 1)]);
        assert_eq!(four_gamete_test(&gametes("00")), vec![("v0".to_string(), "v1".to_string())]);
        // Missing calls do not fabricate the ref gamete.
        assert!(four_gamete_test(&gametes("..")).is_empty());
    }

    #[test]
    fn reroot_at_outgroup_parent_collapses_old_root_and_preserves_path_lengths() {
        // ROOT(4) -> {INT3(3) -> {H0000(0), H1(1)}, H2(2)}
        let mut tree = Tree {
            nodes: vec![
                Node { id: 0, label: "H0000".into(), is_leaf: true, children: vec![], parent: Some(3), branch_length: 1.0, read_count: 1 },
                Node { id: 1, label: "H1".into(), is_leaf: true, children: vec![], parent: Some(3), branch_length: 2.0, read_count: 1 },
                Node { id: 2, label: "H2".into(), is_leaf: true, children: vec![], parent: Some(4), branch_length: 5.0, read_count: 1 },
                Node { id: 3, label: "INT3".into(), is_leaf: false, children: vec![0, 1], parent: Some(4), branch_length: 3.0, read_count: 0 },
                Node { id: 4, label: "ROOT".into(), is_leaf: false, children: vec![3, 2], parent: None, branch_length: 0.0, read_count: 0 },
            ],
            root: 4,
        };
        reroot_at_outgroup_parent(&mut tree, "H0000");

        assert_eq!(tree.root, 3);
        assert_eq!(tree.nodes[3].parent, None);
        // Old root (4) collapses; H2 hangs directly under the new root with its branch length summed through the old root.
        assert_eq!(tree.nodes[2].parent, Some(3));
        assert!((tree.nodes[2].branch_length - 8.0).abs() < 1e-12);
        // Outgroup and sibling keep their original lengths to INT3.
        assert!((tree.nodes[0].branch_length - 1.0).abs() < 1e-12);
        assert!((tree.nodes[1].branch_length - 2.0).abs() < 1e-12);
        let mut kids = tree.nodes[3].children.clone();
        kids.sort();
        assert_eq!(kids, vec![0, 1, 2]);
    }

    #[test]
    fn parse_vcf_splits_multiallelic_sites_and_keeps_first_duplicate() {
        let path = write_vcf(
            "himito_test_parse_vcf_multiallelic.vcf",
            "",
            "chrM\t100\t.\tA\tG,T\t.\tPASS\t.\tHF\t0.3,0.6\n\
             chrM\t200\t.\tC\tT\t.\tPASS\t.\tHF\t0.9\n\
             chrM\t100\t.\tA\tG\t.\tPASS\t.\tHF\t0.99\n",
        );
        let (map, _) = parse_vcf(path.to_str().unwrap()).unwrap();
        std::fs::remove_file(&path).ok();

        assert_eq!(map.get("m.100A>G").copied(), Some(0.3_f32 as f64));
        assert_eq!(map.get("m.100A>T").copied(), Some(0.6_f32 as f64));
        assert_eq!(map.get("m.200C>T").copied(), Some(0.9_f32 as f64));
        // The later duplicate record (HF 0.99) does not overwrite the first.
        assert_eq!(map.len(), 3);
    }

    /// Captures `warn!` lines with the thread that logged them, since tests run in parallel.
    struct WarnLog;

    static WARNINGS: std::sync::Mutex<Vec<(std::thread::ThreadId, String)>> = std::sync::Mutex::new(Vec::new());

    impl log::Log for WarnLog {
        fn enabled(&self, metadata: &log::Metadata) -> bool {
            metadata.level() <= log::Level::Warn
        }

        fn log(&self, record: &log::Record) {
            if self.enabled(record.metadata()) {
                WARNINGS.lock().unwrap().push((std::thread::current().id(), record.args().to_string()));
            }
        }

        fn flush(&self) {}
    }

    /// The left-alignment warnings `parse_vcf` logs on this thread for a VCF carrying `extra_header`.
    fn left_align_warnings(extra_header: &str) -> Vec<String> {
        static LOGGER: WarnLog = WarnLog;
        let _ = log::set_logger(&LOGGER);
        log::set_max_level(log::LevelFilter::Warn);
        let path = write_vcf("himito_test_parse_vcf_norm.vcf", extra_header, "chrM\t100\t.\tA\tG\t.\tPASS\t.\tHF\t0.3\n");
        let (me, start) = (std::thread::current().id(), WARNINGS.lock().unwrap().len());
        parse_vcf(path.to_str().unwrap()).unwrap();
        std::fs::remove_file(&path).ok();
        WARNINGS.lock().unwrap()[start..]
            .iter()
            .filter(|(id, line)| *id == me && line.contains("VCF was not left-aligned"))
            .map(|(_, line)| line.clone())
            .collect()
    }

    #[test]
    fn parse_vcf_warns_once_when_header_lacks_himito_normalization() {
        let hits = left_align_warnings("");
        assert_eq!(hits.len(), 1, "{hits:?}");
        assert!(hits[0].contains("without `--no-left-align`"), "{}", hits[0]);
        assert!(left_align_warnings("##HimitoNormalization=left-aligned\n").is_empty());
    }

    /// A matrix CSV in which every cell of `rows` stands for three identical reads, so each haplotype clears `MIN_READS`.
    fn tripled_csv(rows: &[(&str, &str)]) -> String {
        let mut csv = String::from("variant");
        for r in 1..=3 * rows[0].1.len() {
            csv += &format!(",r{r}");
        }
        for (vid, row) in rows {
            csv += &format!("\n{vid}");
            for c in row.chars() {
                csv += &format!(",{c},{c},{c}");
            }
        }
        csv + "\n"
    }

    /// Run `start` without a VCF on `csv` in a fresh temp dir `dir`; returns the output prefix.
    fn run_small_lineage(dir: &str, csv: &str, debug: bool, tracts: &[crate::tracts::Tract], include_non_snvs: bool) -> String {
        let dir = std::env::temp_dir().join(dir);
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let matrix = dir.join("matrix.csv");
        std::fs::write(&matrix, csv).unwrap();
        let prefix = dir.join("out").to_str().unwrap().to_string();
        start(matrix.to_str().unwrap(), None, 0.01, 0.95, 0.01, 0.1, (0.01, 0.1), tracts, include_non_snvs, 20, 1, debug, &prefix).unwrap();
        prefix
    }

    #[test]
    fn default_tree_uses_only_heteroplasmic_snvs_and_retains_all_reads() {
        // No raw profile has 3 reads: denoising must still proceed.
        let csv = "variant,r1,r2,r3,r4\nm.100A>G,1,1,0,0\nm.200T>C,1,0,1,0\nm.300A>AC,1,1,0,0\nm.400AT>A,1,1,0,0\nm.500AC>GT,1,1,0,0\nm.600A>G,1,1,1,1\n";
        let prefix = run_small_lineage("himito_direct_snvs", csv, true, &[], false);
        let matrix = std::fs::read_to_string(format!("{prefix}.cleaned_matrix_all_variants.csv")).unwrap();
        assert_eq!(matrix.lines().count(), 4);
        assert!(matrix.contains("m.600A>G,1,1,1,1"));
        assert!(matrix.contains("m.100A>G"));
        assert!(matrix.contains("m.200T>C"));
        for suffix in [".cleaned_matrix_all_variants.csv", ".cleaned_haplotype_map.tsv", ".mutation_tree.tsv", ".read_lineage.nwk"] {
            let text = std::fs::read_to_string(format!("{prefix}{suffix}")).unwrap();
            for excluded in ["m.300A>AC", "m.400AT>A", "m.500AC>GT"] {
                assert!(!text.contains(excluded), "{excluded} in {suffix}");
            }
        }
        let tree = std::fs::read_to_string(format!("{prefix}.mutation_tree.tsv")).unwrap();
        assert!(!tree.contains("m.600A>G"));
        let map = std::fs::read_to_string(format!("{prefix}.cleaned_haplotype_map.tsv")).unwrap();
        let total: usize = map.lines().skip(1).map(|row| row.split('\t').nth(2).unwrap().parse::<usize>().unwrap()).sum();
        assert_eq!(total, 4);
    }

    #[test]
    fn snv_filter_rejects_indels_mnvs_ambiguous_and_unchanged_alleles_even_with_vcf() {
        let raw = raw(
            &["m.100A>G", "m.200C>t", "m.300A>AC", "m.400AC>GT", "m.500N>A", "m.600A>A"],
            &["1100"; 6],
        );
        let vcf = HfFilter::FromVcf { map: raw.variants.iter().map(|v| (v.clone(), 0.5)).collect(), min: 0.01, max: 0.95 };
        let filtered = filter_matrix(&raw, &vcf, &[], false);
        assert_eq!(filtered.variants, vec!["m.100A>G", "m.200C>t"]);
    }

    #[test]
    fn raw_cooccurrence_is_written_with_or_without_debug() {
        let csv = tripled_csv(&[("m.100A>G", "1100"), ("m.200C>T", "1010")]);
        for debug in [false, true] {
            let prefix = run_small_lineage(&format!("himito_lineage_debug_{debug}"), &csv, debug, &[], false);
            assert_eq!(Path::new(&format!("{prefix}.raw_haplotype_map.tsv")).exists(), debug);
            let raw_cooccurrence = std::fs::read_to_string(format!("{prefix}.raw_variant_cooccurrence.tsv")).unwrap();
            assert!(raw_cooccurrence.lines().nth(1).unwrap().starts_with("m.100A>G\tm.200C>T\t12\t3\t3\t3\t3\t"));
            assert!(!Path::new(&format!("{prefix}.cleaned_matrix.csv")).exists());
            let violations = std::fs::read_to_string(format!("{prefix}.four_gamete_violations.tsv")).unwrap();
            assert_eq!(violations, "variant_a\tvariant_b\nm.100A>G\tm.200C>T\n");
            let comparison = std::fs::read_to_string(format!("{prefix}.tree_comparison.tsv")).unwrap();
            assert!(comparison.lines().nth(1).unwrap().starts_with("compared\t2\t"));
        }
    }

    #[test]
    fn poly_c_tract_variants_are_left_out_of_the_tree_and_the_export() {
        // m.310T>C is called on few reads; the one read carrying it with m.200 must not nest m.200 under it.
        let csv = "variant,r1,r2,r3,r4,r5,r6,r7,r8\n\
                   m.100A>G,1,1,1,1,0,0,0,0\n\
                   m.200C>T,1,1,0,0,0,0,0,0\n\
                   m.310T>C,1,,,,1,0,,\n\
                   m.16189T>C,1,1,0,0,0,0,0,0\n";
        let prefix = run_small_lineage("himito_poly_c_excluded", csv, false, &[], false);
        let output = |suffix: &str| std::fs::read_to_string(format!("{prefix}.{suffix}")).unwrap();
        for table in ["variant_cooccurrence.tsv", "raw_variant_cooccurrence.tsv", "mutation_tree.tsv",
                      "cleaned_matrix_all_variants.csv"] {
            let text = output(table);
            assert!(!text.contains("m.310T>C") && !text.contains("m.16189T>C"), "{table}: {text}");
            assert!(text.contains("m.100A>G") && text.contains("m.200C>T"), "{table}: {text}");
        }
    }

    #[test]
    fn no_informative_variants_preserves_reads_and_writes_zero_placeholders() {
        let csv = "variant,r1,r2,r3,r4\nm.100A>G,1,0,0,0\nm.200C>T,1,1,1,\nm.300C>CT,1,1,1,1\nm.400T>TA,1,0,0,0\n";
        let prefix = run_small_lineage("himito_no_informative", csv, true, &[], false);
        let output = |suffix: &str| std::fs::read_to_string(format!("{prefix}.{suffix}")).unwrap();
        assert_eq!(output("cleaned_matrix_all_variants.csv"),
            "variant,r1,r2,r3,r4\nm.100A>G,0,0,0,0\nm.200C>T,1,1,1,1\n");
        assert_eq!(output("mutation_tree.tsv").lines().nth(1).unwrap(),
            "0\tROOT\t0\tROOT\t4\tNA\tNA\tNA");
        assert_eq!(output("mutation_tree.tsv").lines().count(), 2);
        assert_eq!(output("read_lineage.nwk"), "(H0000_n4:0[&&NHX:reads=4])ROOT;\n");
        assert!(output("cleaned_haplotype_map.tsv").contains("H0000\t0\t4\tr1,r2,r3,r4"));
        assert_eq!(output("four_gamete_violations.tsv"), "variant_a\tvariant_b\n");
        assert_eq!(output("raw_variant_cooccurrence.tsv").lines().count(), 1);
        assert!(output("tree_comparison.tsv").contains("no_informative_variants\t0\tNA\tNA\tNA\t0.000000\tNA"));
        let report: serde_json::Value = serde_json::from_str(&output("imputation_summary.json")).unwrap();
        assert_eq!(report["scite_changes"]["variant_rows"], 0);
        assert_eq!(report["zero_fallback_changes"]["observed_alt_to_ref"], 1);
        assert_eq!(report["homoplasmic_changes"]["missing_to_alt"], 1);
        assert!(report["model"]["log_likelihood_per_observed_call"].is_null());
    }

    #[test]
    fn uninformative_rows_are_zero_placeholders_even_beside_an_informative_variant() {
        // m.200 is a singleton: it does not enter the tree but stays in the export.
        let csv = "variant,r1,r2,r3,r4,r5,r6\nm.100A>G,1,1,1,0,0,0\nm.200C>T,1,0,0,0,0,0\n";
        let prefix = run_small_lineage("himito_placeholder_beside_informative", csv, false, &[], false);
        assert_eq!(std::fs::read_to_string(format!("{prefix}.cleaned_matrix_all_variants.csv")).unwrap(),
            "variant,r1,r2,r3,r4,r5,r6\nm.100A>G,1,1,1,0,0,0\nm.200C>T,0,0,0,0,0,0\n");
        let report: serde_json::Value = serde_json::from_str(
            &std::fs::read_to_string(format!("{prefix}.imputation_summary.json")).unwrap()).unwrap();
        assert_eq!(report["variants"][1]["source"], "zero_fallback");
    }

    #[test]
    fn rows_above_the_hf_ceiling_are_left_out_of_the_export() {
        let dir = std::env::temp_dir().join("himito_above_ceiling");
        std::fs::create_dir_all(&dir).unwrap();
        let matrix = dir.join("in.csv");
        // m.300 is at 5/6 = 0.83: above --max-hf 0.8, below the 0.95 homoplasmy line.
        let rows = "m.200C>T,1,0,0,0,0,0\nm.300G>A,1,1,1,1,1,0\n";
        let prefix = dir.join("out");
        let prefix = prefix.to_str().unwrap();
        for (informative, kept) in [("m.100A>G,1,1,1,0,0,0\n", "m.100A>G,1,1,1,0,0,0\n"), ("", "")] {
            std::fs::write(&matrix, format!("variant,r1,r2,r3,r4,r5,r6\n{informative}{rows}")).unwrap();
            start(matrix.to_str().unwrap(), None, 0.01, 0.8, 0.01, 0.1, (0.01, 0.1), &[], false, 20, 1, false, prefix).unwrap();
            assert_eq!(std::fs::read_to_string(format!("{prefix}.cleaned_matrix_all_variants.csv")).unwrap(),
                format!("variant,r1,r2,r3,r4,r5,r6\n{kept}m.200C>T,0,0,0,0,0,0\n"));
        }
    }

    #[test]
    fn collapse_hp_keeps_in_tract_snvs_in_the_snv_matrix() {
        let csv = "variant,r1,r2,r3,r4,r5,r6\nm.100A>G,1,1,1,0,0,0\nm.16189T>C,1,1,1,1,0,0\n";
        let prefix = run_small_lineage("himito_collapse_keeps_snv", csv, false, KNOWN_TRACTS, true);
        assert_eq!(std::fs::read_to_string(format!("{prefix}.cleaned_matrix_all_variants.csv")).unwrap(),
            "variant,r1,r2,r3,r4,r5,r6\nm.100A>G,1,1,1,0,0,0\nm.16189T>C,1,1,1,1,0,0\n");
        let all = std::fs::read_to_string(format!("{prefix}.cleaned_matrix_including_non_snvs.csv")).unwrap();
        assert!(all.contains(&hvs1(C10)) && !all.contains("m.16189T>C"), "{all}");
        let report: serde_json::Value = serde_json::from_str(
            &std::fs::read_to_string(format!("{prefix}.imputation_summary.json")).unwrap()).unwrap();
        assert_eq!(report["variants"][1]["source"], "tract_allele");
    }

    #[test]
    fn read_raw_matrix_rejects_malformed_cells_and_duplicate_names() {
        let read = |csv: &str| read_raw_matrix(Cursor::new(csv.to_string())).map_err(|e| e.to_string());
        assert!(read("variant,r1,r2\nm.100A>G,1,\nm.200C>T,0,2\n").is_ok());
        assert!(read("variant,r1,r2\nm.100A>G,1.0,0\n").unwrap_err().contains("'1.0'"));
        assert!(read("variant,r1,r2\nm.100A>G,NA,0\n").unwrap_err().contains("'NA'"));
        assert!(read("variant,r1,r1\nm.100A>G,1,0\n").unwrap_err().contains("read 'r1'"));
        assert!(read("variant,r1,r2\nm.100A>G,1,0\nm.100A>G,0,1\n").unwrap_err().contains("variant 'm.100A>G'"));
    }

    #[test]
    fn legacy_reference_columns_are_excluded_before_lineage_inference() {
        let dir = std::env::temp_dir().join(format!("himito_fixed_reference_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let vcf = write_vcf(
            "himito_fixed_reference.vcf",
            "##reference=mito_ref\n",
            "chrM\t100\t.\tA\tG\t.\tPASS\t.\tHF\t1.0\n",
        );
        let matrix = dir.join("in.csv");
        let prefix = dir.join("out");
        let prefix = prefix.to_str().unwrap();

        for (reference, vcf_path) in [("chrM", None), ("mito_ref", vcf.to_str())] {
            let reads = (1..=20).map(|i| format!("r{i}")).collect::<Vec<_>>().join(",");
            let header = format!("variant,{reads},{reference}\n");
            let calls = ",1".repeat(20);
            std::fs::write(&matrix, format!("{header}m.100A>G{calls},0\n")).unwrap();
            start(matrix.to_str().unwrap(), vcf_path, 0.01, 1.0, 0.01, 0.1, (0.01, 0.1),
                &[], true, 20, 1, false, prefix).unwrap();
            for suffix in ["cleaned_matrix_all_variants.csv", "cleaned_matrix_including_non_snvs.csv"] {
                let output = std::fs::read_to_string(format!("{prefix}.{suffix}")).unwrap();
                assert_eq!(output, format!("variant,{reads}\nm.100A>G{calls}\n"));
            }
        }
        std::fs::remove_file(vcf).ok();
    }

    #[test]
    fn vcf_fixed_alleles_are_appended_once_and_excluded_from_the_model() {
        let vcf = write_vcf(
            "himito_fixed_output.vcf",
            "##FILTER=<ID=Potential_Artifact,Description=\"Potential artifact\">\n",
            "chrM\t100\t.\tA\tG\t.\tPASS\t.\tHF\t0.95\n\
             chrM\t100\t.\tA\tG\t.\tPASS\t.\tHF\t0.99\n\
             chrM\t200\t.\tC\tT\t.\tPASS\t.\tHF\t1.0\n\
             chrM\t300\t.\tA\tG\t.\tPotential_Artifact\t.\tHF\t1.0\n\
             chrM\t400\t.\tA\tAC\t.\tPASS\t.\tHF\t1.0\n\
             chrM\t500\t.\tC\tT\t.\tPASS\t.\tHF\t0.5\n",
        );
        let dir = std::env::temp_dir().join("himito_fixed_vcf_output");
        std::fs::create_dir_all(&dir).unwrap();
        let matrix = dir.join("in.csv");
        std::fs::write(&matrix, "variant,r1,r2,r3,r4\nm.100A>G,1,1,0,\nm.500C>T,1,1,0,\nm.300A>G,1,1,1,1\n").unwrap();
        let prefix = dir.join("out");
        let prefix = prefix.to_str().unwrap();
        // A permissive max HF still leaves the fixed alleles out of the tree.
        start(matrix.to_str().unwrap(), vcf.to_str(), 0.01, 1.0, 0.01, 0.1, (0.01, 0.1),
            &[], false, 20, 1, false, prefix).unwrap();
        let read = |suffix: &str| std::fs::read_to_string(format!("{prefix}.{suffix}")).unwrap();
        assert_eq!(read("cleaned_matrix_all_variants.csv"),
            "variant,r1,r2,r3,r4\nm.500C>T,1,1,0,0\nm.100A>G,1,1,1,1\nm.200C>T,1,1,1,1\n");
        let tree = read("mutation_tree.tsv");
        assert!(tree.contains("m.500C>T"));
        assert!(!tree.contains("m.100A>G") && !tree.contains("m.200C>T"));
        let report: serde_json::Value = serde_json::from_str(&read("imputation_summary.json")).unwrap();
        assert_eq!(report["model"]["status"], "fitted");
        assert_eq!(report["scite_changes"]["observed_calls"], 3);
        assert_eq!(report["scite_changes"]["missing_to_ref"], 1);
        assert_eq!(report["homoplasmic_changes"]["variant_rows"], 2);
        assert_eq!(report["homoplasmic_changes"]["observed_ref_to_alt"], 1);
        assert_eq!(report["homoplasmic_changes"]["added_cells_without_input_row"], 4);
        assert_eq!(report["variants"][0]["model_error_rates"]["fp"], 0.01);
        assert!(report["variants"][1]["model_error_rates"].is_null());

        // Even in the root-only fallback, the VCF excludes the flagged SNV and the export skips the fixed indel.
        start(matrix.to_str().unwrap(), vcf.to_str(), 0.6, 1.0, 0.01, 0.1, (0.01, 0.1),
            &[], false, 20, 1, false, prefix).unwrap();
        assert_eq!(read("cleaned_matrix_all_variants.csv"),
            "variant,r1,r2,r3,r4\nm.500C>T,0,0,0,0\nm.100A>G,1,1,1,1\nm.200C>T,1,1,1,1\n");
        std::fs::remove_file(vcf).ok();
    }

    #[test]
    fn collapse_hp_replaces_hvs1_rows_with_a_tract_allele() {
        let csv = tripled_csv(&[("m.16183A>AC", "1000"), ("m.16189T>TC", "0100"), ("m.100A>G", "1100")]);
        let off: &[crate::tracts::Tract] = &[];
        for (tracts, on) in [(off, false), (KNOWN_TRACTS, true)] {
            let prefix = run_small_lineage(&format!("himito_lineage_collapse_{on}"), &csv, false, tracts, true);
            let snvs = std::fs::read_to_string(format!("{prefix}.cleaned_matrix_all_variants.csv")).unwrap();
            assert_eq!(snvs.lines().count(), 2, "{snvs}");
            assert!(snvs.lines().nth(1).unwrap().starts_with("m.100A>G,"));
            let out = std::fs::read_to_string(format!("{prefix}.cleaned_matrix_including_non_snvs.csv")).unwrap();
            // Uncollapsed, the poly-C calls are left out of the tree and the export altogether.
            assert!(!out.contains("m.16183A>AC") && !out.contains("m.16189T>TC"), "{out}");
            assert_eq!(out.contains("m.16183ACCCCCTCCCC>"), on, "{out}");
        }
    }

    /// rCRS 16183-16193: `A` + `C5` + `T` + `C4`.
    const HVS1: &str = "ACCCCCTCCCC";
    /// The tract with T16189C only: a single run of 10 C's.
    const C10: &str = "ACCCCCCCCCC";
    /// T16189C plus one extra C, spelled either side of the interrupting T.
    const C11: &str = "ACCCCCCCCCCC";

    fn raw(variants: &[&str], rows: &[&str]) -> RawMatrix {
        let n_reads = rows[0].chars().count();
        RawMatrix {
            variants: variants.iter().map(|v| v.to_string()).collect(),
            reads: (1..=n_reads).map(|i| format!("r{i}")).collect(),
            data: rows.iter().map(|r| cells(r)).collect(),
        }
    }

    fn hvs1(alt: &str) -> String {
        format!("m.16183{HVS1}>{alt}")
    }

    #[test]
    fn collapse_tracts_merges_equivalent_spellings_of_one_c_run() {
        // r1 carries the extra C before the interrupting T, r2 after it.
        let out = collapse_tracts(
            raw(&["m.16183A>AC", "m.16189T>TC", "m.16189T>C"], &["1000", "0100", "1111"]),
            KNOWN_TRACTS,
        );
        assert_eq!(out.variants, vec![hvs1(C10), hvs1(C11)]);
        assert_eq!(out.data, vec![cells("0011"), cells("1100")]);
        assert_eq!(out.reads, vec!["r1", "r2", "r3", "r4"]);
    }

    #[test]
    fn collapse_tracts_empty_slice_returns_the_input_unchanged() {
        let input = raw(&["m.16183A>AC", "m.16189T>TC", "m.16189T>C"], &["1000", "0100", "1111"]);
        assert_eq!(collapse_tracts(input.clone(), &[]), input);
    }

    #[test]
    fn collapse_tracts_gives_reference_reads_zero_and_emits_no_reference_row() {
        // r3 carries nothing inside the tract; r1 keeps the T and gains a C; r2 is C10.
        let out = collapse_tracts(raw(&["m.16183A>AC", "m.16189T>C"], &["100", "010"]), KNOWN_TRACTS);
        assert_eq!(out.variants, vec![hvs1(C10), hvs1("ACCCCCCTCCCC")]);
        assert_eq!(out.data, vec![cells("010"), cells("100")]);
    }

    #[test]
    fn collapse_tracts_marks_partially_covered_reads_missing() {
        // r2 is uncovered on one constituent row only, r3 on both.
        let out = collapse_tracts(raw(&["m.16183A>AC", "m.16189T>C"], &["1..", "01."]), KNOWN_TRACTS);
        assert_eq!(out.variants, vec![hvs1("ACCCCCCTCCCC")]);
        assert_eq!(out.data, vec![cells("1..")]);
    }

    #[test]
    fn collapse_tracts_sets_conflicting_reads_missing() {
        for (variants, allele) in [
            // Two insertions after the same offset.
            (["m.16183A>ACC", "m.16183A>AC"], "ACCCCCCTCCCC"),
            // A deletion whose deleted base is also substituted.
            (["m.16188CT>C", "m.16189T>C"], C10),
            // Two different substitutions at one offset.
            (["m.16189T>A", "m.16189T>C"], C10),
        ] {
            let out = collapse_tracts(raw(&variants, &["10", "11"]), KNOWN_TRACTS);
            assert_eq!(out.variants, vec![hvs1(allele)], "{variants:?}");
            assert_eq!(out.data, vec![cells(".1")], "{variants:?}");
        }
    }

    #[test]
    fn collapse_tracts_leaves_variants_straddling_the_boundary_alone() {
        let out = collapse_tracts(raw(&["m.16189T>C", "m.16193CA>C"], &["11", "01"]), KNOWN_TRACTS);
        assert_eq!(out.variants, vec![hvs1(C10), "m.16193CA>C".to_string()]);
        assert_eq!(out.data, vec![cells("11"), cells("01")]);
    }

    #[test]
    fn collapse_tracts_leaves_non_indel_non_snv_names_alone() {
        // An MNV is not collapsible.
        let out = collapse_tracts(raw(&["m.16188CT>GA", "m.16189T>C"], &["10", "11"]), KNOWN_TRACTS);
        assert_eq!(out.variants, vec!["m.16188CT>GA".to_string(), hvs1(C10)]);
        assert_eq!(out.data, vec![cells("10"), cells("11")]);
    }

    #[test]
    fn collapse_tracts_skips_a_tract_whose_reference_does_not_match() {
        // rCRS has C at 16185, so `m.16185G>A` says this is not rCRS; the whole tract passes through untouched.
        let input = raw(&["m.16185G>A", "m.16189T>C"], &["10", "11"]);
        assert_eq!(collapse_tracts(input.clone(), KNOWN_TRACTS), input);
    }

    #[test]
    fn collapse_tracts_keeps_other_rows_in_place() {
        let out = collapse_tracts(
            raw(
                &["m.100A>G", "m.16189T>C", "m.200C>T", "m.16183A>AC", "m.300G>A"],
                &["10", "11", "01", "10", "11"],
            ),
            KNOWN_TRACTS,
        );
        assert_eq!(
            out.variants,
            vec!["m.100A>G".to_string(), hvs1(C10), hvs1(C11), "m.200C>T".to_string(), "m.300G>A".to_string()]
        );
        assert_eq!(out.data, vec![cells("10"), cells("01"), cells("10"), cells("01"), cells("11")]);
    }

    #[test]
    fn tract_alleles_are_judged_on_matrix_frequency_with_or_without_a_vcf() {
        // Two tract alleles at 2/4 = 0.50, plus m.3243A>G, which the VCF lists.
        let csv = "variant,r1,r2,r3,r4\n\
                   m.16183A>AC,1,0,0,0\n\
                   m.16189T>TC,0,1,0,0\n\
                   m.16189T>C,1,1,1,1\n\
                   m.3243A>G,1,1,0,0\n";
        let raw = collapse_tracts(read_raw_matrix(Cursor::new(csv)).unwrap(), KNOWN_TRACTS);
        let kept = |hf: HfFilter| filter_matrix(&raw, &hf, KNOWN_TRACTS, true).variants;
        let vcf = |max| HfFilter::FromVcf { map: [("m.3243A>G".to_string(), 0.3)].into(), min: 0.2, max };
        let all = vec![hvs1(C10), hvs1(C11), "m.3243A>G".to_string()];
        assert_eq!(kept(vcf(0.95)), all);
        assert_eq!(kept(HfFilter::FromMatrix { min: 0.2, max: 0.95 }), all);
        // A ceiling below 0.50 drops both tract alleles even on the VCF path.
        assert_eq!(kept(vcf(0.4)), vec!["m.3243A>G"]);
        assert!(kept(HfFilter::FromMatrix { min: 0.2, max: 0.4 }).is_empty());
    }

    fn sample(name: &str, variants: &[&str], rows: &[&str], pass: Option<&[&str]>) -> SampleMatrix {
        let mut m = raw(variants, rows);
        m.reads = (0..m.reads.len()).map(|i| format!("r{i}")).collect();
        SampleMatrix {
            name: name.into(),
            raw: m,
            pass: pass.map(|p| p.iter().map(|v| v.to_string()).collect()),
        }
    }

    #[test]
    fn downsample_keeps_target_reads_in_order_and_is_seeded() {
        let mut a = raw(&["m.10A>G", "m.20C>T"], &["0101010101", "1100110011"]);
        let full = a.clone();
        let mut b = a.clone();
        downsample_reads(&mut a, 4, 7);
        downsample_reads(&mut b, 4, 7);
        assert_eq!(a, b);
        assert_eq!(a.reads.len(), 4);
        assert!(a.data.iter().all(|row| row.len() == 4));
        let idx: Vec<usize> = a.reads.iter().map(|r| full.reads.iter().position(|f| f == r).unwrap()).collect();
        assert!(idx.windows(2).all(|w| w[0] < w[1]));
        for (row, full_row) in a.data.iter().zip(&full.data) {
            assert_eq!(*row, idx.iter().map(|&i| full_row[i]).collect::<Vec<_>>());
        }
        let mut small = full.clone();
        downsample_reads(&mut small, 10, 7);
        assert_eq!(small, full);
    }

    #[test]
    fn merge_fills_reference_only_between_covered_flanks() {
        // Mother has rows at 100 and 300; the father's private 200 lies between them, 400 beyond.
        let mother = sample("M", &["m.100A>G", "m.300C>T"], &["11.", "1.1"], None);
        let father = sample("F", &["m.200G>A", "m.400T>C"], &["11", "1."], None);
        let merged = merge_samples(&[mother, father]);
        assert_eq!(merged.variants, ["m.100A>G", "m.200G>A", "m.300C>T", "m.400T>C"]);
        assert_eq!(merged.reads, ["M:r0", "M:r1", "M:r2", "F:r0", "F:r1"]);
        let cells = |s: &str| s.chars().map(|c| c.to_digit(10).map(|d| d as u8)).collect::<Vec<_>>();
        // 100: father flanks wrap around (400 | 200).
        assert_eq!(merged.data[0], cells("11.0."));
        // 200: only mother read 0 covers both 100 and 300.
        assert_eq!(merged.data[1], cells("0..11"));
        assert_eq!(merged.data[2], cells("1.10."));
        // 400: mother flanks wrap around (300 | 100).
        assert_eq!(merged.data[3], cells("0..1."));
    }

    #[test]
    fn merge_keeps_non_pass_rows_only_when_another_sample_contributes_them() {
        let a = sample("A", &["m.100A>G", "m.200G>A"], &["10", "01"], Some(&["m.100A>G"]));
        let b = sample("B", &["m.200G>A", "m.300C>T"], &["11", "10"], Some(&["m.200G>A"]));
        let merged = merge_samples(&[a, b]);
        // 300 is PASS nowhere; 200 is PASS in B only, and A keeps its own calls for it.
        assert_eq!(merged.variants, ["m.100A>G", "m.200G>A"]);
        assert_eq!(merged.data[1], vec![Some(0), Some(1), Some(1), Some(1)]);
    }

    #[test]
    fn start_multi_balances_reads_and_writes_merged_matrix() {
        let dir = std::env::temp_dir().join(format!("himito_multi_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let write = |file: &str, n: usize, rows: &[(&str, &dyn Fn(usize) -> u8)]| {
            let path = dir.join(file);
            let mut text = format!(",{}\n", (0..n).map(|i| format!("r{i}")).collect::<Vec<_>>().join(","));
            for (name, call) in rows {
                text += &format!("{name},{}\n", (0..n).map(|i| call(i).to_string()).collect::<Vec<_>>().join(","));
            }
            std::fs::write(&path, text).unwrap();
            path.to_str().unwrap().to_string()
        };
        let one = |_: usize| 1u8;
        let half = |i: usize| (i % 2) as u8;
        let father = write("f.csv", 40, &[("m.73A>G", &one), ("m.5000A>G", &one), ("m.16519T>C", &one)]);
        let mother = write("m.csv", 20, &[("m.73A>G", &one), ("m.3243A>G", &half), ("m.16519T>C", &one)]);
        let child = write("c.csv", 10, &[("m.73A>G", &one), ("m.3243A>G", &half), ("m.16519T>C", &one)]);
        let prefix = dir.join("trio").to_str().unwrap().to_string();
        let names: Vec<String> = ["Father", "Mother", "Proband"].iter().map(|s| s.to_string()).collect();
        start_multi(&[&father, &mother, &child], &[], &names, Some(1), 0.01, 0.95, 0.01, 0.1, (0.01, 0.1),
            &[], false, 20, 1, false, &prefix).unwrap();
        let merged = read_raw_matrix(File::open(format!("{prefix}.merged.matrix.csv")).unwrap()).unwrap();
        assert_eq!(merged.reads.len(), 30);
        for name in &names {
            assert_eq!(merged.reads.iter().filter(|r| r.starts_with(&format!("{name}:"))).count(), 10);
        }
        // The father's private allele is reference in the maternal line, not missing.
        let private = merged.variants.iter().position(|v| v == "m.5000A>G").unwrap();
        assert_eq!(row_hf(&merged.data[private]), (10, 20, 1.0 / 3.0));
        assert!(start_multi(&[&father, &mother], &[], &names, Some(1), 0.01, 0.95, 0.01, 0.1, (0.01, 0.1),
            &[], false, 20, 1, false, &prefix).is_err());
        std::fs::remove_dir_all(&dir).ok();
    }
}

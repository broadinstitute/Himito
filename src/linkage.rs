//! Read-linkage rescue of low-frequency SNVs: a sub-2% lineage marker rides on the same molecules as the
//! other markers; a sequencing error does not.

use std::collections::{HashMap, HashSet};
use std::path::Path;
use std::sync::Arc;
use std::time::Instant;

use anyhow::{Context, Result};
use rayon::prelude::*;
use rust_htslib::bam::{self, record::{Aux, Cigar}, Read as HtsRead};
use rustc_hash::FxHashMap;
use crate::denoise::base_to_idx;
use crate::scite::lchoose;

// Candidate alleles: HF in [MIN_HF, MAX_HF) and at least MIN_AC carriers among the good reads.
const MIN_HF: f64 = 0.004;
const MAX_HF: f64 = 0.20;
const MIN_AC: u32 = 10;
/// Pairs at most this many bp apart are not tested.
const MIN_DIST: u32 = 20;
/// Reads whose error rate is above this quantile are dropped.
const ERR_QUANTILE: f64 = 0.95;
// Pair rule thresholds, on both strands together and on each strand.
const MIN_SHARED: u32 = 5;
const MIN_SHARED_STRAND: u32 = 3;
const MIN_COCOVER: u32 = 50;
const MIN_COCOVER_STRAND: u32 = 30;
const MIN_ENRICH: f64 = 10.0;
const MAX_LOG10P: f64 = -10.0;
const MAX_STRAND_LOG10P: f64 = -5.0;

/// An accepted allele with its most significant partner; `pos` is 0-based like `call::Variant::pos` for SNPs.
#[derive(Debug, Clone, PartialEq)]
pub struct LinkCall {
    pub pos: usize,
    pub ref_allele: String,
    pub alt_allele: String,
    pub ac: u32,
    pub dp: u32,
    pub fwd: u32,
    pub rev: u32,
    pub partner_name: String,
    pub shared: u32,
    pub enrich: f64,
    pub log10p: f64,
}

#[derive(Debug, Default)]
pub struct LinkSummary {
    pub reads: usize,
    pub bad_reads: usize,
    pub candidates: usize,
    pub pairs_tested: usize,
    pub pairs_passing: usize,
    pub accepted: usize,
}

/// log10 P(X >= k) for X ~ Hypergeometric(population `n_total`, `k_succ` successes, `n_draw` draws).
pub fn log10_hyper_sf(k: u32, n_total: u32, k_succ: u32, n_draw: u32) -> f64 {
    if k == 0 {
        return 0.0;
    }
    let k_succ = k_succ.min(n_total);
    let n_draw = n_draw.min(n_total);
    let lo = k.max(n_draw.saturating_sub(n_total - k_succ));
    let hi = k_succ.min(n_draw);
    if lo > hi {
        return f64::NEG_INFINITY;
    }
    let ln_den = lchoose(n_total as f64, n_draw as f64);
    let terms: Vec<f64> = (lo..=hi)
        .map(|x| {
            lchoose(k_succ as f64, x as f64) + lchoose((n_total - k_succ) as f64, (n_draw - x) as f64) - ln_den
        })
        .collect();
    let m = terms.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let ln_sf = m + terms.iter().map(|t| (t - m).exp()).sum::<f64>().ln();
    (ln_sf / std::f64::consts::LN_10).min(0.0)
}

struct ReadInfo {
    reverse: bool,
    has_primary: bool,
    err: f64,
}

struct Candidate {
    pos: u32,
    ref_base: u8,
    alt_base: u8,
    ac: u32,
    dp: u32,
    fwd: u32,
    rev: u32,
    reads: Vec<u32>,
    callable: Arc<[u32]>,
}

fn nm_tag(rec: &bam::Record) -> Option<f64> {
    match rec.aux(b"NM") {
        Ok(Aux::I8(v)) => Some(v as f64),
        Ok(Aux::U8(v)) => Some(v as f64),
        Ok(Aux::I16(v)) => Some(v as f64),
        Ok(Aux::U16(v)) => Some(v as f64),
        Ok(Aux::I32(v)) => Some(v as f64),
        Ok(Aux::U32(v)) => Some(v as f64),
        _ => None,
    }
}

/// Query bases in the alignment, soft clips excluded (pysam's `query_alignment_length`).
fn query_alignment_length(rec: &bam::Record) -> u32 {
    rec.cigar()
        .iter()
        .map(|c| match c {
            Cigar::Match(l) | Cigar::Ins(l) | Cigar::Equal(l) | Cigar::Diff(l) => *l,
            _ => 0,
        })
        .sum()
}

/// Pair rule on both strands together or on one strand (`per_strand`): of `n_total` reads co-covering
/// alleles A and B, `k_succ` carry A, `n_draw` carry B and `k` carry both. `Some((enrichment, log10 p))` if it passes.
fn pair_rule(k: u32, n_total: u32, k_succ: u32, n_draw: u32, per_strand: bool) -> Option<(f64, f64)> {
    let (min_cover, min_shared, max_log10p) = if per_strand {
        (MIN_COCOVER_STRAND, MIN_SHARED_STRAND, MAX_STRAND_LOG10P)
    } else {
        (MIN_COCOVER, MIN_SHARED, MAX_LOG10P)
    };
    if n_total < min_cover || k < min_shared {
        return None;
    }
    let enrich = k as f64 * n_total as f64 / (k_succ as f64 * n_draw as f64);
    if enrich < MIN_ENRICH {
        return None;
    }
    let lp = log10_hyper_sf(k, n_total, k_succ, n_draw);
    (lp <= max_log10p).then_some((enrich, lp))
}

/// Evaluate both strands using one population of jointly callable molecules.
fn score_pair(calls: impl Iterator<Item = (bool, bool, bool)>) -> Option<(u32, f64, f64)> {
    let mut counts = [[0u32; 4]; 2];
    for (reverse, a, b) in calls {
        let strand = &mut counts[reverse as usize];
        strand[0] += u32::from(a && b);
        strand[1] += 1;
        strand[2] += u32::from(a);
        strand[3] += u32::from(b);
    }
    let [k, n, a, b] = std::array::from_fn(|i| counts[0][i] + counts[1][i]);
    let (enrich, lp) = pair_rule(k, n, a, b, false)?;
    for [k, n, a, b] in counts {
        pair_rule(k, n, a, b, true)?;
    }
    Some((k, enrich, lp))
}

type ScoredPair = (u32, u32, u32, f64, f64);

#[derive(Default)]
pub(crate) struct RescueEvidence {
    candidates: Vec<LinkCall>,
    pairs: Vec<ScoredPair>,
    strands: FxHashMap<String, bool>,
}

impl RescueEvidence {
    pub(crate) fn candidates(&self) -> &[LinkCall] {
        &self.candidates
    }

    fn select(&self, pairs: impl IntoIterator<Item = ScoredPair>) -> Vec<LinkCall> {
        let mut best: Vec<Option<(u32, u32, f64, f64)>> = vec![None; self.candidates.len()];
        for (a, b, shared, enrich, lp) in pairs {
            for (allele, partner) in [(a, b), (b, a)] {
                let slot = &mut best[allele as usize];
                if slot.is_none_or(|old| lp < old.3) {
                    *slot = Some((partner, shared, enrich, lp));
                }
            }
        }
        let names: Vec<_> = self.candidates.iter().map(LinkCall::name).collect();
        self.candidates.iter().zip(best).filter_map(|(allele, partner)| {
            let (partner, shared, enrich, log10p) = partner?;
            Some(LinkCall {
                partner_name: names[partner as usize].clone(),
                shared,
                enrich,
                log10p,
                ..allele.clone()
            })
        }).collect()
    }

    pub(crate) fn recheck(
        &self,
        read_record: &HashMap<String, Vec<serde_json::Value>>,
        cover_record: &HashMap<String, HashSet<String>>,
    ) -> Vec<LinkCall> {
        let calls: Vec<_> = self.candidates.iter().map(|candidate| {
            let name = candidate.name();
            (crate::call::alt_reads(read_record, &name), cover_record.get(&name))
        }).collect();
        let passing: Vec<_> = self.pairs.par_iter().filter_map(|&(a, b, ..)| {
            let (alt_a, cover_a) = &calls[a as usize];
            let (alt_b, cover_b) = &calls[b as usize];
            let (cover_a, cover_b) = ((*cover_a)?, (*cover_b)?);
            let (shared, enrich, lp) = score_pair(cover_a.intersection(cover_b).filter_map(|read| {
                let reverse = *self.strands.get(read)?;
                Some((reverse, alt_a.contains(read.as_str()), alt_b.contains(read.as_str())))
            }))?;
            Some((a, b, shared, enrich, lp))
        }).collect();
        self.select(passing)
    }
}

impl LinkCall {
    fn name(&self) -> String {
        format!("m.{}{}>{}", self.pos + 1, self.ref_allele, self.alt_allele)
    }
}

/// Discover candidate rescue pairs in the raw, pre-denoise BAM.
pub(crate) fn rescue(bam_path: &Path, refseq: &[u8], ref_name: &str) -> Result<(RescueEvidence, LinkSummary)> {
    let t0 = Instant::now();
    let mut summary = LinkSummary::default();
    let open = || bam::Reader::from_path(bam_path).with_context(|| format!("cannot open linkage BAM {bam_path:?}"));

    // Pass 1, per read: strand of the primary, error rate (max NM / aligned query length over its
    // records).
    let mut reader = open()?;
    let tid = match reader.header().tid(ref_name.as_bytes()) {
        Some(t) => t as i32,
        None => {
            eprintln!("Warning: linkage rescue: contig {ref_name} not in {}; skipped", bam_path.display());
            return Ok((RescueEvidence::default(), summary));
        }
    };
    let mut ids: FxHashMap<Vec<u8>, u32> = FxHashMap::default();
    let mut reads: Vec<ReadInfo> = Vec::new();
    let mut warned_nm = false;
    let mut rec = bam::Record::new();
    while let Some(r) = reader.read(&mut rec) {
        r.context("linkage BAM read error")?;
        if rec.is_unmapped() || rec.is_secondary() || rec.tid() != tid {
            continue;
        }
        let id = match ids.get(rec.qname()) {
            Some(&id) => id,
            None => {
                let id = reads.len() as u32;
                ids.insert(rec.qname().to_vec(), id);
                reads.push(ReadInfo { reverse: rec.is_reverse(), has_primary: false, err: 0.0 });
                id
            }
        };
        let info = &mut reads[id as usize];
        if !rec.is_supplementary() && !info.has_primary {
            info.reverse = rec.is_reverse();
            info.has_primary = true;
        }
        let nm = nm_tag(&rec);
        if nm.is_none() && !warned_nm {
            eprintln!("Warning: linkage rescue: records without an NM tag count as error rate 0");
            warned_nm = true;
        }
        let qlen = query_alignment_length(&rec);
        if qlen > 0 {
            info.err = info.err.max(nm.unwrap_or(0.0) / qlen as f64);
        }
    }
    summary.reads = reads.len();
    if reads.is_empty() {
        return Ok((RescueEvidence::default(), summary));
    }
    let mut errs: Vec<f64> = reads.iter().map(|r| r.err).collect();
    errs.sort_unstable_by(|a, b| a.total_cmp(b));
    let err_cut = errs[(ERR_QUANTILE * (errs.len() - 1) as f64) as usize];
    let bad: Vec<bool> = reads.iter().map(|r| r.err > err_cut).collect();
    summary.bad_reads = bad.iter().filter(|&&b| b).count();

    // Pass 2: candidate alleles from a pileup of the good reads.
    let mut reader = open()?;
    let mut plp = reader.pileup();
    plp.set_max_depth(i32::MAX as u32);
    let mut last_col = vec![u32::MAX; reads.len()];
    let mut cands: Vec<Candidate> = Vec::new();
    for p in plp {
        let col = p.context("linkage pileup error")?;
        if col.tid() as i32 != tid {
            continue;
        }
        let pos = col.pos();
        let Some(ref_base) = refseq.get(pos as usize).map(|b| b.to_ascii_uppercase()) else { continue };
        let Some(ref_idx) = base_to_idx(ref_base) else { continue };
        let mut counts = [0u32; 4];
        let mut callable = Vec::new();
        let mut alt_obs: Vec<(u32, usize)> = Vec::new();
        for a in col.alignments() {
            if a.is_del() || a.is_refskip() {
                continue;
            }
            let Some(qpos) = a.qpos() else { continue };
            let rec = a.record();
            if rec.is_secondary() {
                continue;
            }
            let Some(&id) = ids.get(rec.qname()) else { continue };
            // One observation per read per column, even with overlapping records.
            if bad[id as usize] || last_col[id as usize] == pos {
                continue;
            }
            if let Some(bi) = base_to_idx(rec.seq()[qpos]) {
                last_col[id as usize] = pos;
                callable.push(id);
                counts[bi] += 1;
                if bi != ref_idx {
                    alt_obs.push((id, bi));
                }
            }
        }
        let depth = callable.len() as u32;
        if depth == 0 {
            continue;
        }
        callable.sort_unstable();
        let callable: Arc<[u32]> = callable.into();
        for bi in 0..4 {
            let ac = counts[bi];
            let hf = ac as f64 / depth as f64;
            if bi == ref_idx || ac < MIN_AC || hf < MIN_HF || hf >= MAX_HF {
                continue;
            }
            let mut ids_here: Vec<u32> = alt_obs.iter().filter(|o| o.1 == bi).map(|o| o.0).collect();
            ids_here.sort_unstable();
            let rev = ids_here.iter().filter(|&&r| reads[r as usize].reverse).count() as u32;
            cands.push(Candidate {
                pos,
                ref_base,
                alt_base: b"ACGT"[bi],
                ac,
                dp: depth,
                fwd: ac - rev,
                rev,
                reads: ids_here,
                callable: Arc::clone(&callable),
            });
        }
    }
    summary.candidates = cands.len();

    // Candidate pairs more than MIN_DIST apart sharing at least MIN_SHARED carriers.
    let n_c = cands.len();
    let pos_of: Vec<u32> = cands.iter().map(|c| c.pos).collect();
    let mut index: Vec<Vec<u32>> = vec![Vec::new(); reads.len()];
    for (ci, c) in cands.iter().enumerate() {
        for &r in &c.reads {
            index[r as usize].push(ci as u32);
        }
    }
    let mut pairs: Vec<(u32, u32)> = (0..n_c)
        .into_par_iter()
        .map_init(
            || (vec![0u32; n_c], Vec::<u32>::new()),
            |(cnt, touched), a| {
                let first_b = pos_of.partition_point(|&p| p <= pos_of[a] + MIN_DIST) as u32;
                for &r in &cands[a].reads {
                    let lst = &index[r as usize];
                    let from = lst.partition_point(|&b| b < first_b);
                    for &b in &lst[from..] {
                        if cnt[b as usize] == 0 {
                            touched.push(b);
                        }
                        cnt[b as usize] += 1;
                    }
                }
                let mut out = Vec::new();
                for &b in touched.iter() {
                    if cnt[b as usize] >= MIN_SHARED {
                        out.push((a as u32, b));
                    }
                    cnt[b as usize] = 0;
                }
                touched.clear();
                out
            },
        )
        .flatten()
        .collect();
    pairs.sort_unstable();
    summary.pairs_tested = pairs.len();

    let passing: Vec<ScoredPair> = pairs.par_iter().filter_map(|&(ia, ib)| {
        let (a, b) = (&cands[ia as usize], &cands[ib as usize]);
        let (short, long) = if a.callable.len() <= b.callable.len() {
            (&a.callable, &b.callable)
        } else {
            (&b.callable, &a.callable)
        };
        let calls = short.iter().filter(|r| long.binary_search(r).is_ok()).map(|&r| {
            (reads[r as usize].reverse, a.reads.binary_search(&r).is_ok(), b.reads.binary_search(&r).is_ok())
        });
        let (shared, enrich, lp) = score_pair(calls)?;
        Some((ia, ib, shared, enrich, lp))
    }).collect();
    summary.pairs_passing = passing.len();

    let mut endpoints: Vec<_> = passing.iter().flat_map(|&(a, b, ..)| [a, b]).collect();
    endpoints.sort_unstable();
    endpoints.dedup();
    let pairs = passing.into_iter().map(|(a, b, k, enrich, lp)| {
        (endpoints.binary_search(&a).unwrap() as u32,
         endpoints.binary_search(&b).unwrap() as u32, k, enrich, lp)
    }).collect();
    let candidates = endpoints.into_iter().map(|i| {
        let c = &cands[i as usize];
        LinkCall {
            pos: c.pos as usize,
            ref_allele: (c.ref_base as char).to_string(),
            alt_allele: (c.alt_base as char).to_string(),
            ac: c.ac,
            dp: c.dp,
            fwd: c.fwd,
            rev: c.rev,
            partner_name: String::new(),
            shared: 0,
            enrich: 0.0,
            log10p: 0.0,
        }
    }).collect::<Vec<_>>();
    summary.accepted = candidates.len();
    let strands = ids.into_iter().filter_map(|(name, id)| {
        (!bad[id as usize]).then(|| (String::from_utf8_lossy(&name).into_owned(), reads[id as usize].reverse))
    }).collect();
    println!(
        "Linkage rescue: {} reads ({} above error {:.3} dropped), {} candidates, {} pairs tested, {} pairs passing, {} accepted, {:.1} s",
        summary.reads,
        summary.bad_reads,
        err_cut,
        summary.candidates,
        summary.pairs_tested,
        summary.pairs_passing,
        summary.accepted,
        t0.elapsed().as_secs_f64()
    );
    Ok((RescueEvidence { candidates, pairs, strands }, summary))
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::rngs::StdRng;
    use rand::{Rng, SeedableRng};
    use crate::call::{merge_link_calls, write_vcf, Variant};
    use rust_htslib::bam::header::{Header, HeaderRecord};
    use rust_htslib::bam::record::{CigarString, Record};
    use rust_htslib::bam::{Format, Writer};
    use std::collections::HashMap;
    use std::path::PathBuf;

    const REF_LEN: usize = 1000;
    const N_READS: usize = 2000;

    fn rescue(path: &Path, reference: &[u8], name: &str) -> Result<(Vec<LinkCall>, LinkSummary)> {
        let (evidence, summary) = super::rescue(path, reference, name)?;
        Ok((evidence.select(evidence.pairs.iter().copied()), summary))
    }

    fn fixture_ref() -> Vec<u8> {
        let mut rng = StdRng::seed_from_u64(11);
        (0..REF_LEN).map(|_| b"ACGT"[rng.random_range(0..4)]).collect()
    }

    fn alt_of(b: u8) -> u8 {
        match b {
            b'A' => b'G',
            b'G' => b'A',
            b'C' => b'T',
            _ => b'C',
        }
    }

    fn tmp_dir(tag: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("himito_linkage_{}_{}", tag, std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    fn rec(name: &str, tid: i32, pos: usize, seq: &[u8], flags: u16, nm: i32) -> Record {
        let mut rec = Record::new();
        rec.set(name.as_bytes(), Some(&CigarString(vec![Cigar::Match(seq.len() as u32)])), seq, &vec![30u8; seq.len()]);
        rec.set_tid(tid);
        rec.set_pos(pos as i64);
        rec.set_mapq(60);
        rec.set_flags(flags);
        rec.push_aux(b"NM", Aux::I32(nm)).unwrap();
        rec
    }

    /// Writes `chrm` after a few chr1 reads under header `chr1`, `chrM`: chrM is tid 1, so a
    /// `tid() == 0` assumption sees nothing.
    fn write_bam(tag: &str, chrm: &[Record]) -> PathBuf {
        let mut header = Header::new();
        for (name, len) in [("chr1", 100usize), ("chrM", REF_LEN)] {
            let mut sq = HeaderRecord::new(b"SQ");
            sq.push_tag(b"SN", name);
            sq.push_tag(b"LN", &len.to_string());
            header.push_record(&sq);
        }
        let path = tmp_dir(tag).join("in.bam");
        let mut w = Writer::from_path(&path, &header, Format::Bam).unwrap();
        for i in 0..5 {
            w.write(&rec(&format!("c1_{i}"), 0, 0, &[b'T'; 50], 0, 0)).unwrap();
        }
        for r in chrm {
            w.write(r).unwrap();
        }
        path
    }

    /// `N_READS` full-length reads alternating forward/reverse; read `i` carries allele A (at `pa`) when `a(i)`.
    fn run_scenario(
        tag: &str,
        pa: usize,
        pb: usize,
        a: impl Fn(usize) -> bool,
        b: impl Fn(usize) -> bool,
        nm: impl Fn(usize) -> i32,
    ) -> (Vec<LinkCall>, LinkSummary) {
        let refseq = fixture_ref();
        let reads: Vec<Record> = (0..N_READS)
            .map(|i| {
                let mut seq = refseq.clone();
                for (p, on) in [(pa, a(i)), (pb, b(i))] {
                    if on {
                        seq[p] = alt_of(refseq[p]);
                    }
                }
                rec(&format!("r{i}"), 1, 0, &seq, if i % 2 == 1 { 16 } else { 0 }, nm(i))
            })
            .collect();
        rescue(&write_bam(tag, &reads), &refseq, "chrM").unwrap()
    }

    #[test]
    fn log10_hyper_sf_matches_reference_vectors() {
        for (k, n_total, k_succ, n_draw, want) in [
            (53, 2635, 68, 65, -84.22),
            (17, 4040, 30, 25, -32.64),
            (11, 4000, 129, 117, -2.92),
            (2, 1000, 20, 20, -1.24),
            (1, 1000, 20, 20, -0.48),
        ] {
            let got = log10_hyper_sf(k, n_total, k_succ, n_draw);
            assert!((got - want).abs() <= 0.01, "({k},{n_total},{k_succ},{n_draw}) -> {got}, want {want}");
        }
        assert_eq!(log10_hyper_sf(0, 1000, 20, 20), 0.0);
    }

    #[test]
    fn linked_on_both_strands_is_accepted() {
        // Reads 0..40: 20 forward + 20 reverse carry both alleles.
        let (calls, summary) = run_scenario("both", 200, 700, |i| i < 40, |i| i < 40, |_| 10);
        assert_eq!(summary.candidates, 2);
        assert_eq!(summary.pairs_tested, 1);
        assert_eq!(summary.pairs_passing, 1);
        assert_eq!(calls.len(), 2, "{calls:?}");
        let refseq = fixture_ref();
        let a = &calls[0];
        assert_eq!(a.pos, 200);
        assert_eq!(a.ref_allele, (refseq[200] as char).to_string());
        assert_eq!(a.alt_allele, (alt_of(refseq[200]) as char).to_string());
        assert_eq!((a.ac, a.dp, a.fwd, a.rev, a.shared), (40, 2000, 20, 20, 40));
        assert_eq!(a.partner_name, format!("m.701{}>{}", refseq[700] as char, alt_of(refseq[700]) as char));
        assert!(a.log10p <= -10.0 && a.enrich >= 10.0);
        assert_eq!(calls[1].pos, 700);
    }

    #[test]
    fn both_platforms_rescue_linked_snvs_only_with_bam_and_rescue_enabled() {
        let dir = tmp_dir("pacbio_toggle");
        let reference = fixture_ref();
        let fasta = dir.join("reference.fa");
        let graph = dir.join("empty.gfa");
        std::fs::write(&fasta, format!(">chrM\n{}\n", std::str::from_utf8(&reference).unwrap())).unwrap();
        // No graph candidates: both output SNVs must come from linkage.
        std::fs::write(&graph, "H\tVN:Z:1.0\n").unwrap();
        let records: Vec<_> = (0..400).map(|i| {
            let mut seq = reference.clone();
            if i < 20 {
                for pos in [200, 700] {
                    seq[pos] = alt_of(seq[pos]);
                }
            }
            rec(&format!("r{i}"), 1, 0, &seq, if i % 2 == 0 { 0 } else { 16 }, 2)
        }).collect();
        let bam = write_bam("pacbio_toggle", &records);
        for (label, platform, input, enabled, expected) in [
            ("pb_on", "pacbio", Some(bam.as_path()), true, 2),
            ("pb_off", "pacbio", Some(bam.as_path()), false, 0),
            ("ont_on", "ont-r10", Some(bam.as_path()), true, 2),
            ("ont_off", "ont-r10", Some(bam.as_path()), false, 0),
            ("graph", "pacbio", None, false, 0),
        ] {
            let vcf = dir.join(format!("{label}.vcf"));
            crate::call::start(
                &graph, &fasta, 21, 2, &vcf, "TEST", 0.002, platform, 0.01, 0.2,
                input, 0.05, None, 0.1, 0.7, 1000, true, enabled, None, false, false,
            );
            let text = std::fs::read_to_string(&vcf).unwrap();
            let calls: Vec<_> = text.lines().filter(|l| !l.starts_with('#')).collect();
            assert_eq!(calls.len(), expected, "{label}");
            assert!(calls.iter().all(|l| l.contains("\tPASS\t") && l.contains(";LINKAGE_RESCUED;LINK=")));
            let matrix = std::fs::read_to_string(vcf.with_extension("matrix.csv")).unwrap();
            assert_eq!(matrix.lines().skip(1).count(), expected, "{label}");
        }
        std::fs::remove_dir_all(dir).unwrap();
    }

    /// `ont-denoised` call with linkage rescue on 400 reads, 20 of which carry two linked SNVs,
    /// over an empty graph and a reference named `reference_name`. Returns the VCF records.
    fn denoised_rescue_calls(tag: &str, reference_name: &str, base_quality: u8) -> Vec<String> {
        let dir = tmp_dir(tag);
        let reference = fixture_ref();
        let fasta = dir.join("reference.fa");
        let graph = dir.join("empty.gfa");
        std::fs::write(&fasta, format!(">{reference_name}\n{}\n", std::str::from_utf8(&reference).unwrap())).unwrap();
        std::fs::write(&graph, "H\tVN:Z:1.0\n").unwrap();
        let records: Vec<_> = (0..400).map(|i| {
            let mut seq = reference.clone();
            if i < 20 {
                for pos in [200, 700] {
                    seq[pos] = alt_of(seq[pos]);
                }
            }
            let name = format!("r{i}");
            let mut record = rec(&name, 1, 0, &seq, if i % 2 == 0 { 0 } else { 16 }, 2);
            let cigar = CigarString(vec![Cigar::Match(seq.len() as u32)]);
            record.set(name.as_bytes(), Some(&cigar), &seq, &vec![base_quality; seq.len()]);
            record
        }).collect();
        let bam = write_bam(tag, &records);
        let vcf = dir.join("out.vcf");
        crate::call::start(
            &graph, &fasta, 21, 2, &vcf, "TEST", 0.002, "ont-denoised", 0.01, 0.2,
            Some(bam.as_path()), 0.05, None, 0.1, 0.7, 1000, true, true, None, false, false,
        );
        let text = std::fs::read_to_string(&vcf).unwrap();
        std::fs::remove_dir_all(dir).unwrap();
        text.lines().filter(|l| !l.starts_with('#')).map(String::from).collect()
    }

    #[test]
    fn denoised_snv_recount_keeps_snvs_when_the_bam_has_no_base_qualities() {
        // Control: the same reads at Q30 pass the default Q20 recount.
        assert_eq!(denoised_rescue_calls("recount_q30", "chrM", 30).len(), 2);
        // 255 is BAM's missing quality: there is nothing to recount, so the calls keep their own counts.
        let calls = denoised_rescue_calls("recount_no_quality", "chrM", 255);
        assert_eq!(calls.len(), 2, "{calls:?}");
        assert!(calls.iter().all(|l| l.contains("\tPASS\t") && l.ends_with("\tGT:AD:HF\t1:20:0.05")), "{calls:?}");
    }

    #[test]
    fn denoised_snv_recount_is_skipped_when_the_reference_is_not_a_bam_contig() {
        // Genotyping and linkage rescue already skip an unknown contig; the recount must not exit.
        assert!(denoised_rescue_calls("recount_contig", "NC_012920.1", 30).is_empty());
    }

    #[test]
    fn gaps_cannot_supply_joint_callable_coverage() {
        let reference = fixture_ref();
        let (a, b) = (199, 699);
        let records: Vec<_> = (0..N_READS).map(|i| {
            let mut seq = reference.clone();
            let name = format!("r{i}");
            let forward_or_reverse = if i % 2 == 0 { 0 } else { 16 };
            if i < 40 {
                seq[a] = alt_of(seq[a]);
                seq[b] = alt_of(seq[b]);
                return rec(&name, 1, 0, &seq, forward_or_reverse, 0);
            }
            let gap = if i % 4 < 2 { a } else { b };
            seq.remove(gap);
            let mut record = rec(&name, 1, 0, &seq, forward_or_reverse, 0);
            let cigar = CigarString(vec![
                Cigar::Match(gap as u32), Cigar::Del(1),
                Cigar::Match((REF_LEN - gap - 1) as u32),
            ]);
            record.set(name.as_bytes(), Some(&cigar), &seq, &vec![30; seq.len()]);
            record
        }).collect();
        let (calls, summary) = rescue(&write_bam("callable_gaps", &records), &reference, "chrM").unwrap();
        assert_eq!(summary.candidates, 2);
        assert_eq!(summary.pairs_tested, 1);
        assert!(calls.is_empty());
    }

    #[test]
    fn recheck_drops_stale_pairs_and_uses_a_surviving_partner() {
        let candidates = vec![link(199, "A", "C"), link(399, "G", "T"), link(699, "C", "A")];
        let names: Vec<_> = candidates.iter().map(LinkCall::name).collect();
        let molecules: Vec<_> = (0..N_READS).map(|i| format!("r{i}")).collect();
        let strands = molecules.iter().enumerate().map(|(i, r)| (r.clone(), i % 2 == 1)).collect();
        let evidence = RescueEvidence {
            candidates,
            pairs: vec![(0, 1, 40, 50.0, -60.0), (0, 2, 40, 50.0, -55.0)],
            strands,
        };
        let cover = names.iter().map(|n| (n.clone(), molecules.iter().cloned().collect())).collect();
        let mut alt: HashMap<_, Vec<_>> = names.iter().map(|n| (
            n.clone(), molecules[..40].iter().map(|r| serde_json::json!(r)).collect()
        )).collect();
        assert_eq!(evidence.recheck(&alt, &cover).len(), 3);
        alt.insert(names[1].clone(), vec![serde_json::json!(molecules[0])]);
        let accepted = evidence.recheck(&alt, &cover);
        assert_eq!(accepted.len(), 2);
        assert_eq!(accepted[0].partner_name, names[2]);
        assert_eq!(accepted[1].partner_name, names[0]);
        alt.insert(names[2].clone(), molecules[40..80].iter().map(|r| serde_json::json!(r)).collect());
        assert!(evidence.recheck(&alt, &cover).is_empty());
    }

    #[test]
    fn linked_on_one_strand_only_is_rejected() {
        // The 2542A/2567A case: all 40 shared carriers are forward (even indices).
        let fwd40 = |i: usize| i % 2 == 0 && i < 80;
        let (calls, summary) = run_scenario("one", 200, 700, fwd40, fwd40, |_| 10);
        assert_eq!(summary.candidates, 2);
        assert_eq!(summary.pairs_tested, 1);
        assert_eq!(summary.pairs_passing, 0);
        assert!(calls.is_empty(), "{calls:?}");
    }

    #[test]
    fn independent_alleles_are_rejected() {
        let mut rng = StdRng::seed_from_u64(3);
        let a: Vec<usize> = rand::seq::index::sample(&mut rng, N_READS, 40).into_vec();
        let b: Vec<usize> = rand::seq::index::sample(&mut rng, N_READS, 40).into_vec();
        let (calls, summary) =
            run_scenario("indep", 200, 700, |i| a.contains(&i), |i| b.contains(&i), |_| 10);
        assert_eq!(summary.candidates, 2);
        assert_eq!(summary.pairs_passing, 0);
        assert!(calls.is_empty(), "{calls:?}");
    }

    #[test]
    fn linkage_only_on_bad_reads_is_rejected() {
        // The 40 carriers are the highest-error reads, above the 95th percentile.
        let (calls, summary) =
            run_scenario("bad", 200, 700, |i| i < 40, |i| i < 40, |i| if i < 40 { 200 } else { 10 });
        assert_eq!(summary.bad_reads, 40);
        assert_eq!(summary.candidates, 0);
        assert!(calls.is_empty(), "{calls:?}");
    }

    #[test]
    fn reads_split_into_two_records_co_cover_both_alleles() {
        // Like a read split at the circular origin.
        let refseq = fixture_ref();
        let mut reads = Vec::new();
        for (start, end, alt_at, flag) in [(0usize, 300usize, 100usize, 0u16), (600, 1000, 900, 2048)] {
            for i in 0..N_READS {
                let mut seq = refseq[start..end].to_vec();
                if i < 40 {
                    seq[alt_at - start] = alt_of(refseq[alt_at]);
                }
                reads.push(rec(&format!("r{i}"), 1, start, &seq, flag | if i % 2 == 1 { 16 } else { 0 }, 3));
            }
        }
        let (calls, summary) = rescue(&write_bam("split", &reads), &refseq, "chrM").unwrap();
        assert_eq!(summary.reads, N_READS);
        assert_eq!(summary.pairs_passing, 1, "{summary:?}");
        assert_eq!(calls.len(), 2, "{calls:?}");
        assert_eq!(calls[0].dp, N_READS as u32);
    }

    #[test]
    fn alleles_within_min_dist_are_never_tested() {
        // Exactly MIN_DIST apart and perfectly linked.
        let (calls, summary) = run_scenario("dist", 200, 200 + MIN_DIST as usize, |i| i < 40, |i| i < 40, |_| 10);
        assert_eq!(summary.candidates, 2);
        assert_eq!(summary.pairs_tested, 0);
        assert!(calls.is_empty(), "{calls:?}");
    }

    fn snp(pos: usize, r: &str, a: &str, filter: Option<&str>) -> Variant {
        Variant {
            pos,
            ref_allele: r.into(),
            alt_allele: a.into(),
            variant_type: "SNP".into(),
            allele_count: 30,
            filter: filter.map(String::from),
        }
    }

    fn link(pos: usize, r: &str, a: &str) -> LinkCall {
        LinkCall {
            pos,
            ref_allele: r.into(),
            alt_allele: a.into(),
            ac: 12,
            dp: 1000,
            fwd: 6,
            rev: 6,
            partner_name: "m.901C>T".into(),
            shared: 9,
            enrich: 40.0,
            log10p: -14.5,
        }
    }

    #[test]
    fn already_pass_allele_is_not_reemitted_and_filtered_graph_snv_is_cleared() {
        let graph = vec![
            snp(199, "A", "G", None),
            snp(699, "C", "T", Some("Strand_bias")),
            snp(799, "G", "A", Some("Strand_bias")),
        ];
        let links = vec![link(199, "A", "G"), link(400, "T", "C"), link(699, "C", "T")];
        let (merged, new_calls) = merge_link_calls(&graph, &links);
        assert_eq!(new_calls.added, vec![link(400, "T", "C")]);
        assert_eq!(merged.len(), 3);
        assert_eq!(merged[0].filter, None);
        assert_eq!(merged[1].filter, None, "linked filtered SNV gets FILTER cleared");
        assert_eq!(merged[2].filter.as_deref(), Some("Strand_bias"), "unlinked stays flagged");

        let path = tmp_dir("vcf").join("out.vcf");
        let coverage: HashMap<usize, usize> = [(199, 100), (699, 100), (799, 100)].into_iter().collect();
        write_vcf(&merged, &coverage, &path, "s1", "chrM", REF_LEN, 0.015, true, Some(&new_calls), None, &std::collections::HashSet::new(), None, &[]).unwrap();
        let vcf = std::fs::read_to_string(&path).unwrap();
        assert!(vcf.contains("##INFO=<ID=LINK,"), "{vcf}");
        let body: Vec<&str> = vcf.lines().filter(|l| !l.starts_with('#')).collect();
        let pos: Vec<&str> = body.iter().map(|l| l.split('\t').nth(1).unwrap()).collect();
        assert_eq!(pos, vec!["200", "401", "700", "800"], "{vcf}");
        assert_eq!(body[1], "chrM\t401\t.\tT\tC\t.\tPASS\tDP=1000;LINKAGE_RESCUED;LINK=m.901C>T,-14.50\tGT:AD:HF\t1:12:0.012");
        assert!(body[2].contains("\tPASS\tDP=100;LINKAGE_RESCUED;LINK=m.901C>T,-14.50\t"), "{}", body[2]);
        assert!(vcf.contains("##INFO=<ID=LINKAGE_RESCUED,Number=0,Type=Flag,"));
        assert!(!body[0].contains(";LINK"));
        assert!(!body[3].contains(";LINK"));

        // Without a linkage run the header has no LINK line.
        write_vcf(&merged, &coverage, &path, "s1", "chrM", REF_LEN, 0.015, true, None, None, &std::collections::HashSet::new(), None, &[]).unwrap();
        assert!(!std::fs::read_to_string(&path).unwrap().contains("ID=LINK"));
    }
}

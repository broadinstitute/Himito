# Himito User Guide

## Overview

Himito is a specialized tool for building mitochondrial anchor-based graphical genomes from long-read sequencing data. It provides a comprehensive pipeline for mitochondrial genome analysis, including filtering nuclear mitochondrial sequences (NUMTs), assembling major haplotypes, calling variants, and analyzing methylation signals.

## Table of Contents

- [Installation](#installation)
- [Quick Start](#quick-start)
- [Commands](#commands)
- [Workflows](#workflows)
- [Input Requirements](#input-requirements)
- [Output Files](#output-files)
- [VCF output schema](#vcf-output-schema)
- [Best Practices](#best-practices)
- [Troubleshooting](#troubleshooting)

## Installation

### Prerequisites

- Rust programming language
- Long-read sequencing data (BAM format)
- Mitochondrial reference genome (FASTA format)
- (Optional) Paired short-read sequencing data (BAM or FASTA format)

### Step 1: Install Rust

### install rust
```
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
```
### Step 2: Install Himito

### install and run Himito
```
git clone https://github.com/broadinstitute/Himito.git
cd Himito
cargo build --release
```

## Quick Start

Here's a basic workflow to get started with Himito:

```
# filter NUMTs-derived reads
./target/release/Himito filter -i <input.bam> -c <chromosome in bam, e.g. "chrM"> -m <mt_output.bam> -n <numts_output.bam>

# construct graph
./target/release/Himito build -i <mt_output.bam> -k <kmer_size> -r <NC_012920.1.fasta> -o <output.gfa> 

# (Optional) prune graph using short read sequence data
msbwt2-build -o sr_msbwt.npy <srWGS.chrM.fasta.gz>
./target/release/Himito correct -g <output.gfa> -b <bwt_file, e.g. sr_msbwt.npy> -o <corrected.gfa> -m <minimal_supporting_sr> -q <query_length, should be less than short read length>

# call variants from graph (-b: raw mt BAM for strand filter and the matrix)
./target/release/Himito call -g <output.gfa> -r <NC_012920.1.fasta> -s <sampleid> -d <data_type> -o <output.vcf> -b <mt_output.bam>

# extract major haplotype from graph
./target/release/Himito asm -g <output.gfa>  -o <output.majorhaplotpe.fasta> -s <header string, e.g. "HG002 major haplotype">

# call methylation signals
./target/release/Himito methyl -g <output.annotated.gfa> -p <min_prob> -b <mt_test.bam> -o <methyl.bed>
```

Himito Docker can be downloaded at docker hub: [us.gcr.io/broad-dsp-lrma/hangsuunc/himito:v1.1.0](us.gcr.io/broad-dsp-lrma/hangsuunc/himito:v1.1.0).

## Commands
### filter - Remove NUMTs Reads
Separates genuine mitochondrial reads from nuclear mitochondrial sequences (NUMTs).

```
./target/release/Himito filter [OPTIONS]
```
Required Parameters:
- -i, --input <FILE>: Input BAM file containing long reads
- -c, --chromosome <STRING>: Mitochondrial chromosome name (e.g., "chrM", "MT", "M")
- -m, --mt-output <FILE>: Output BAM file for mitochondrial reads
- -n, --numts-output <FILE>: Output BAM file for NUMTs reads

Example:
```
./target/release/Himito filter -i HG002.bam -c chrM -m HG002_mt.bam -n HG002_numts.bam
```

### build - Construct Mitochondrial Graph
Creates a graph representation of the mitochondrial genome from filtered reads.

```
./target/release/Himito build [OPTIONS]
```
Required Parameters:
- -i, --input <FILE>: Input BAM file (mitochondrial reads only)
- -k, --kmer-size <INT>: K-mer size for graph construction, please choose your k carefully: too small k will give you a hair ball and mess up the downstream assembly; too large k will not compress the reads. Maybe draw your graph and make sure it is a circle.
- -r, --reference <FILE>: Mitochondrial reference genome (FASTA)
- -o, --output <FILE>: Output graph file (GFA format)

Example:
```
./target/release/Himito build -i HG002_mt.bam -k 21 -r rCRS.fasta -o HG002_mt.gfa
```
### correct - Prune graph paths using short read sequence data
Prune paths in the raw graph based on its kmer-counts in the short reads data

```
msbwt2-build -o sr_msbwt.npy <srWGS.chrM.fasta.gz>
./target/release/Himito correct [OPTIONS]
```
Required Parameters:
- -g --graphfile <File>: Input GFA file for short read correction
- -b --bwt_file <File>: msBWT file (.npy) constructed using srWGS reads aligned to chrM
- -o --outputfile <File>: Output GFA file for downstream analysis
- -m --min_support_counts <INT>: the minimal number of short reads supporting each path, paths with supports less than this threshold will be trimmed.
- -q --query_length <INT>: the Kmer length for querying the short read msBWT, path with length less than K will not be kmerized. K should be less than the short read length.

Example:
```
msbwt2-build -o sr_msbwt.npy srWGS.chrM.fasta.gz

./target/release/Himito correct -g HG002_mt.gfa -b sr_msbwt.npy -o HG002_mt_sr.gfa -m 10 -q 99

```

### call - Variant Calling
Identifies homoplasmic and heteroplasmic variants from the mitochondrial graph.

```
./target/release/Himito call [OPTIONS]
```

Required Parameters:
- -g, --graphfile <FILE>: Input graph file (GFA format)
- -r, --reference-fasta <FILE>: Mitochondrial reference genome (FASTA)
- -s, --sample-id <STRING>: Sample identifier
- -d, --data-type <STRING>: pacbio, ont-r9, ont-r10 or ont-denoised
- -o, --output-file <FILE>: Output VCF file

Optional:
- -b, --bam <FILE>: raw (pre-denoise) BAM of the same reads. Both platforms use graph
  counts and depth for calling and graph genotypes for permutation filtering. The BAM
  supplies strand information, a recheck of strand-flagged indels, optional linkage rescue
  and final read genotypes. `--input-bam` is an alias. Without a BAM, both matrices
  use graph genotypes.
- Linkage rescue of low-frequency SNVs runs in `call` and `quick-start`. It is on by
  default for the ONT data types and off for PacBio. `--linkage-rescue` turns it on
  for PacBio and `--no-linkage-rescue` turns it off for ONT. `call` rescues only
  with `--bam`. Rescue also recovers the linked alleles of a contaminating
  haplotype; see `--flag-second-haplotype`. Himito rechecks each pair using molecules
  with callable genotypes at both sites. The VCF INFO flag `LINKAGE_RESCUED`
  marks newly added SNVs and filtered graph SNVs promoted to PASS. Both carry
  `LINK` with the partner allele and log10 hypergeometric p-value. SNVs that
  already passed remain unmarked.

Advanced options are hidden from `-h` and listed by `--help`: `-k`, `-m`, `-v`, `-p`, `-f`,
`--strand-bias-threshold`, `--indel-false-threshold`, `--permutation-frequency-threshold`,
`--permutation-rounds`, `--no-left-align`. The full text of `-h` and `--help` for `call`,
`quick-start` and `lineage` is in [`docs/cli/`](cli/).

The strand-bias action, permutation mode and genotyping gates are set by the data-type preset.
For `ont-denoised`, SNVs skip permutation testing but remain co-occurrence partners for eligible indels. Allele-count, frequency and strand-bias filters still apply. The `ont-r9` and `ont-r10` presets retain SNV permutation testing. Use `call -d ont-denoised` only with a graph built from denoised reads. If denoising fails in `quick-start`, Himito falls back to the raw BAM and the `ont-r10` calling preset.

### Second haplotype (contamination or mixture)

With `--flag-second-haplotype`, Himito looks for reads that are not the sample's own mtDNA:
reads of another haplotype (REF at the sample's own variants, sharing a linked set of other
variants) and single reads that revert the sample's homoplasmic variants at four or more
separated sites. If any are found, every haplotype is called again on its own reads.

The usual outputs (`.vcf`, `.matrix.csv`, `.evidence_matrix.csv`, `.raw_matrix.csv`) then
describe the sample's own reads only, so AD, DP and HF are not diluted by the foreign reads.
Each foreign haplotype gets its own `.hapN.vcf` and `.hapN.matrix.csv` (N = 2, 3, …, at most
eight), which `lineage` takes like any other pair. Every VCF of a split sample carries a header
line `##HimitoHaplotype=index=N;of=M;reads=R;total=T`, and `.read_assignment.tsv` lists the
haplotype of each read.

Himito warns when 40% or more of the reads are foreign, because which haplotype is the
sample's own is then uncertain, and when eight foreign haplotypes were found.

`--report-second-haplotype` only reports: every read is kept, and the foreign variants are
labelled FILTER `Second_haplotype`.

The assembly (`.fasta`) and methylation (`.bed`) outputs of `quick-start` still use all reads.

With `-d ont-denoised`, `quick-start` and `call --bam` use Q20 or higher bases from the original BAM to recount SNVs after graph filtering. Use `--snv-min-base-quality 30` for Q30 or `--snv-min-base-quality 0` for graph counts. PacBio and raw ONT retain graph counts by default. Without a BAM, `call` uses graph counts and rejects explicit positive cutoffs.

The recount updates SNV DP, AD and HF, and reapplies the configured HF floor (1% by default for ONT). Only aligned A/C/G/T bases with known qualifying quality contribute. If the BAM has no base qualities, or the reference name is not one of its contigs, Himito prints a warning and keeps graph counts. Graph discovery, indel counts and per-read genotype scoring are unchanged. The graph allele-count threshold applies before recounting. A high cutoff can reduce sensitivity at low coverage.

Example:

```
./target/release/Himito call -g HG002_mt.gfa -r rCRS.fasta -s HG002 -d pacbio -o HG002_variants.vcf
```

### lineage - Lineage Tree

Infers a mutation tree and a read-level lineage tree from the read x variant matrix of `call`
or `quick-start`. By default the tree uses heteroplasmic SNVs with HF in
`[--min-hf, min(--max-hf, 0.95))`. The README describes the outputs; the full option list is in
[`docs/cli/`](cli/).

```
./target/release/Himito lineage -m HG002.matrix.csv -v HG002.vcf -o HG002 -d pacbio
```

#### Joint tree of several samples

Give one matrix per sample to place the reads of several samples (a trio, tissues of one
donor, time points) on one tree:

```
./target/release/Himito lineage -m child.evidence_matrix.csv mother.evidence_matrix.csv \
                                 -v child.vcf mother.vcf \
                                 -s child mother \
                                 -o family -d pacbio
```

- `-m`: one matrix per sample. Use `<prefix>.evidence_matrix.csv` with the VCF, so that a
  sample keeps its own calls at an allele that passes only in another sample.
- `-s, --sample-names`: required, one unique name per matrix, in the same order. Reads are
  renamed `<sample>:<read>` in every output.
- `-v`: optional. Give either none or one VCF per matrix, in the same order. Each sample then
  contributes only its PASS alleles. Without VCFs every matrix row is contributed.
- `-d` and the error rates apply to all samples, so combine samples of one data type.

How the samples are combined:

1. **Downsampling.** Each sample is randomly downsampled to the read count of the smallest
   sample, so that a deep sample does not dominate the heteroplasmy estimates.
   `--downsample-seed` (default 42) makes this reproducible; `--no-downsample` keeps every read.
2. **Merging.** The merged matrix has one row per allele contributed by any sample. Where a
   sample has no row for an allele, a read is set to reference if the sample's nearest rows on
   both sides cover that read, and left missing otherwise.
3. **Heteroplasmy.** HF is recomputed on the merged matrix; the HF values of the VCFs are not
   used. An allele that is homoplasmic in one sample and absent from another is therefore
   heteroplasmic in the joint analysis and becomes a tree mutation separating the samples.

The merged input is written to `<output_prefix>.merged.matrix.csv`. All other outputs are the
same as for one sample.

With a single matrix, `--sample-names`, `--no-downsample` and `--downsample-seed` have no
effect and read names are left unchanged.

### asm - Primary Assembly Extraction
Extracts the major haplotype sequence from the mitochondrial graph.

```
./target/release/Himito asm [OPTIONS]
```

Required Parameters:
- -g, --graph <FILE>: Input graph file (GFA format)
- -o, --output <FILE>: Output FASTA file
- -s, --header <STRING>: FASTA header string

Example:
```
./target/release/Himito asm -g HG002_mt.gfa -o HG002_major_hap.fasta -s "HG002 mitochondrial major haplotype"
```

### methyl - Methylation Analysis
Analyzes methylation signals from the mitochondrial reads.

```
./target/release/Himito methyl [OPTIONS]
```

Required Parameters:
- -g, --graph <FILE>: Input annotated graph file (GFA format), should be the output of Himito call
- -p, --min-prob <FLOAT>: Minimum probability threshold for methylation calls
- -b, --bam <FILE>: Input BAM file with methylation tags
- -o, --output <FILE>: Output BED file

Example:
```
./target/release/Himito methyl -g HG002_mt.annotated.gfa -p 0.7 -b HG002_mt.bam -o HG002_methylation.bed
```

### denoise - ONT Read Denoising
Corrects sequencing errors in an ONT BAM before graph construction. Substitution
correction runs for any `ont-*` data type (pacbio and other data types pass through
unchanged); small-indel correction is available in addition but is **opt-in**.

```
./target/release/Himito denoise [OPTIONS]
```

Required Parameters:
- -i, --input <FILE>: Input BAM (coordinate-sorted)
- -o, --output <FILE>: Output denoised BAM
- -r, --reference <FILE>: Mitochondrial reference genome (FASTA)

Commonly used optional parameters (run `Himito denoise --help` for the full list):
- -d, --data-type <STRING>: pacbio, ont-r9, ont-r10 or ont-denoised; only `ont-*` is denoised, pacbio passes through unchanged [default: ont-r10]
- --vaf <FLOAT>: minimal VAF for a substitution allele to be kept [default: 0.03]
- --stats <FILE>: optional path to write denoise statistics as JSON

The strand-candidacy gates are fixed: an allele needs at least 2 observations on each
strand, and one below 0.7 within-column frequency must not be strand-skewed (binomial
p < 0.01 against the column's own strand mix *and* a forward-fraction shift of at least 0.20).

Example:
```
./target/release/Himito denoise -i HG002_mt.bam -o HG002_mt.denoised.bam -r rCRS.fasta -d ont-r10 --stats HG002_denoise_stats.json
```

#### Small-indel denoising (ONT, opt-in)

`Himito denoise --indels` extends substitution correction to indels shorter than
`MAX_INDEL_LEN` (5, exclusive — so lengths 1-4). Reads are reassigned at
left-normalized indel sites in both directions: a read can lose a spurious indel,
gain a consensus indel it dropped, or snap from one indel allele to another of the
same kind.

Correction aggressiveness is governed by a repeat-context-scaled error rate: an indel
inside a long homopolymer must clear a much higher frequency bar than the same indel
in unique sequence, because that is where ONT's indel errors concentrate. A read only
leaves its own allele when that allele's frequency falls below `eps / (1 - eps)` of a
competing one.

**Enabled by Quick Start.** `Himito quick-start -d ont-denoised` denoises the mt BAM
**with indel correction on**. Running `Himito denoise --indels` yourself is only needed
for a standalone, stepwise run.

**The model constants below are unvalidated starting points, not tuned claims** — they
are pending a validation sweep against `lineage_sim` (graph/matrix cleanliness with no
regression in tree score or indel precision/recall).

Indel flags (from `Himito denoise --help`):
- `--indels`: enable small-indel (<5bp) correction in addition to substitutions [off by default]
- `--indel-protect-vaf <FLOAT>`: an allele carried by at least this fraction of reads at a site is never corrected away, whatever candidacy says [default: 0.2]

The rest of the indel model is fixed in `src/denoise_indel.rs`: `MAX_INDEL_LEN` 5 (exclusive,
so lengths 1-4), `VAF_ABS_MIN` 0.05, the per-read error rate `eps(L) = ERR0 * ERR_SCALE^(L-1)`
capped at `ERR_CAP` (0.01, 1.5, 0.4), `EXCESS_ALPHA` 1e-3, `DELTA` 0.3 and `INDEL_FLANK` 5.

**Candidacy floor and `--indel-protect-vaf`.** An indel allele is a candidate only if its VAF
reaches `max(VAF_ABS_MIN, 1.5 * eps(L))` and its count is a significant excess over `eps(L)`
(binomial, `EXCESS_ALPHA` Bonferroni-corrected over sites), where `L` is the reference
repeat-context length. In deep repeats the floor climbs steeply (about 0.11 at L = 6, 0.26 at
L = 8, 0.6 from L = 11), so in the mtDNA poly-C tracts (m.303-315, m.16184-16193) genuine
heteroplasmic indels would otherwise be reverted to reference. `--indel-protect-vaf` guards
against that: an allele carried by at least that fraction of reads is kept regardless of
candidacy, **except** when it was rejected by the strand-bias gate (suspected single-strand
artifacts are what the denoiser exists to remove).

**Sensitivity floor in repeats.** The effective revert threshold is therefore
`min(max(VAF_ABS_MIN, 1.5 * eps(L)), protect_vaf)`. At the stock 0.2 that is a flat 0.2 for
every repeat context `L >= 8`: an indel below ~20% VAF in a homopolymer or tandem repeat of
length 8 or more is reverted whatever the error-model constants are. In shorter contexts the
error model decides, and it always sets the MAP crossover, i.e. *which* allele a sub-threshold
read is moved to. Lowering `--indel-protect-vaf` is the only way to raise sensitivity below
20% VAF in long repeats, at the cost of protecting more errors.

**Known limitation — methylation tags are lost on any structurally-changed read.** A
read loses its `MM`/`ML`/`MN` (methylation) tags and its `NM`/`MD`/`cs` tags whenever at
least one indel edit was actually applied to it — a **structural** change, not a
**length** change. Those are not the same trigger: an insertion at one site and a
deletion at another site can offset each other, leaving the read's SEQ length
unchanged while its CIGAR is rewritten and every downstream query offset still shifts.
A length check would silently miss exactly that case. These tags are indexed by the
read's own base positions and cannot survive either kind of change. This is safe in
the standard pipeline because methylation aggregation (`Himito methyl`) reads the
*original* mt BAM, not the denoised one — but an indel-denoised BAM must not itself be
used as a methylation input.

**Known limitation — do not re-run the denoiser on its own output.** Allele
frequencies are computed once from the input BAM and decisions are applied once.
Feeding already-denoised reads back into another `denoise --indels` pass would let
each pass shift the frequencies the next pass sees, compounding correction rather than
converging.

**Diagnostics.** When `--stats` is given, the JSON includes counters worth checking
after a run:
- `indel_edits_emitted_but_not_applied`: should normally be zero; a non-zero value
  means edits were emitted that the rewrite step could not apply.
- `indel_events_out_of_span`, `indel_events_duplicate_site`: bookkeeping counters for
  events that fell outside a read's aligned span or collided on the same site.
- `assignments_skipped_*`: counters for reads skipped during reassignment (e.g.
  insufficient flank).
- `reassignments_by_hp_length`: shows how much correction fired inside long
  homopolymers, broken down by homopolymer length.

## Workflows
### WDL Workflows

Himito includes WDL (Workflow Description Language) workflows for running on cloud platforms. Check the wdl/ directory for available workflows.

Basic Analysis Pipeline (wdl/Himito_methyl.wdl)

- Quality Control: Ensure your BAM file is properly indexed and contains long reads
- Filtering: Remove NUMTs contamination using the filter command
- Graph Construction: Build the mitochondrial graph with appropriate k-mer size
- Variant Calling: Identify variants and estimate heteroplasmy levels
- Assembly: Extract consensus sequences for downstream analysis
- Methylation: Analyze epigenetic modifications (if data available)


## Input Requirements
### lrWGS BAM File 
- Must be coordinate-sorted and indexed (.bai file)

- Should contain long reads (PacBio, Oxford Nanopore)

- Reads should be mapped to a reference genome including mitochondrial chromosome

- For methylation analysis: BAM should contain modification tags (MM, ML tags)

### (Optional) srWGS BAM File
- BAM file should be sorted and indexed

- (Recommended) Subset to reads aligned to chrM, convert BAM to FASTA/FASTA.gz

- Construct msBWT using [rust-msBWT](https://github.com/HudsonAlpha/rust-msbwt)

- Run ```Himito correct``` with proper parameters according to the srWGS data features




### Reference Genome
- Mitochondrial reference in FASTA format
- Common references: NC_012920.1 (revised Cambridge Reference Sequence)
- Should match the reference used for initial read mapping

## Output Files

### Default file naming (`quick-start` and stepwise runs)

Many outputs share the same basename you pass with `-o` / `--output-prefix` (`quick-start`) or the explicit paths you pass to each subcommand. Typical artifacts:

| Extension / pattern | Description |
| --------------------- | ----------- |
| `.mt.bam`, `.numts.bam` | Mitochondrial and NUMT-partitioned reads (`filter` / `quick-start`) |
| `.gfa` | Sequence graph (`build` / `quick-start`; methylation step may update annotated graph) |
| `.fasta` | Major-haplotype assembly (`asm` / `quick-start`) |
| `.vcf` | Variant calls from graph-discovered candidates after genotyping and permutation filtering (`call` / `quick-start`) |
| `.bed` | Methylation summary (`methyl` / `quick-start`) |
| `.raw_matrix.csv` | Graph genotypes of every candidate before strand-bias and permutation filtering (`call` / `quick-start`) |
| `.matrix.csv` | Read × variant matrix of the PASS records of the VCF (`call` / `quick-start`) |
| `.evidence_matrix.csv` | The same matrix with every record of the VCF, flagged ones included; for `lineage --collapse-hp` and joint trees, together with the VCF |
| `.read_assignment.tsv` | With `--flag-second-haplotype`: the haplotype of each read (`1` the sample's own, `2`… foreign, `NA` foreign without a haplotype) |
| `.hapN.vcf`, `.hapN.matrix.csv` | With `--flag-second-haplotype`, one pair per foreign haplotype, called on its own reads |

The **matrix CSV** has header `variant`, then one column per read name. Each row is a variant identifier. A cell contains `1` for ALT, `0` for a callable non-ALT genotype, or is empty for a missing genotype. `.raw_matrix.csv` is produced before permutation-based filtering. `.matrix.csv` holds the PASS records of the final VCF and `.evidence_matrix.csv` all of its records. For both ONT and PacBio, `.raw_matrix.csv` contains graph genotypes. With a BAM, Himito re-genotypes sites after permutation filtering and rechecks linkage candidates against these genotypes. Counts in the final matrix can differ from the VCF counts.

### Graph Files (.gfa)
- Contains the mitochondrial genome graph structure
- Can be visualized with tools like Bandage
- Used as input for variant calling and assembly and methylation analysis

Example (GFA):

```text
H	VN:Z:1.0
S	A000022	TAACCACTCACGGGAGCTCTC	PG:J:{"pos":22}
S	A000044	ATGCATTTGGTATTTTCGTCT	PG:J:{"pos":44}
S	A000066	GGGGGTATGCACGCGATAGCA	PG:J:{"pos":66}
S	A000088	TGCGAGACGCTGGAGCCGGAG	PG:J:{"pos":88}
S	A000110	ACCCTATGTCGCAGTATCTGT	PG:J:{"pos":110}
...
S	E00001.0000	AGAAGTTATTATCTCGAACTGACACTGA	PG:J:{"dst":["A012540"],"reads":["m64012_190920_173625/161154834/ccs"],"src":["SOURCE"]}	RC:i:1
S	E00001.0001	CTCTCCCTAAGCTTCAACTAGA	PG:J:{"dst":["A012584"],"reads":["m64012_190920_173625/161154834/ccs","m64011_190901_095311/93847814/ccs"], "src":["A012540"],"variants":"36=1D7="}	RC:i:15
...
L	A010010	+	E00084.0016	+	0M
L	E00084.0016	+	A010054	+	0M
L	A010384	+	E00084.0017	+	0M

```

In this example, `S` lines are graph segments (Anchor nodes, e.g. A010010; edge nodes e.g. E00084.0016) and `L` lines connect segments with an overlap (`0M`).



### Variant Files (.vcf)
Himito writes **VCF v4.2** (uncompressed). Records are **sorted by position** (then type, REF, ALT for ties). The final list passed to `write_vcf` is produced after **allele-count / heteroplasmy filtering** and **permutation-based filtering** when you use `call` or `quick-start`.

Standard tools can read the file as a normal single-sample VCF. If your reference contig name in the FASTA header is not `chrM`, note that **data lines still use `CHROM=chrM`** in the emitted VCF body while the header **`##contig=<ID=…>`** reflects the first sequence name and length from your reference FASTA.

### VCF output schema

**Header (meta-lines)**  
Himito emits at least:

- `##fileformat=VCFv4.2`
- `##reference=<reference_sequence_name>`
- `##contig=<ID=…,length=…>` for the mitochondrial reference contig (from your FASTA’s first sequence name and length)
- `##INFO=<ID=DP,Number=1,Type=Integer,Description="Read Depth">`
- `##FORMAT=<ID=GT,…>`, `##FORMAT=<ID=AD,…>`, `##FORMAT=<ID=HF,…>` (genotype, allele depth, heteroplasmic fraction)

**Column header**

`#CHROM  POS  ID  REF  ALT  QUAL  FILTER  INFO  FORMAT  <sample_id>`

`<sample_id>` is the value you pass to `-s` / `--sample-id` (`call` or `quick-start`).

**Body fields**

| Field | Content |
| ----- | ------- |
| CHROM | `chrM` on each data line |
| POS | 1-based position on the reference. |
| ID | `.` |
| REF / ALT | Reference and alternate alleles (SNP or symbolic indel representation as produced by the caller) |
| QUAL | `.` |
| FILTER | `.` |
| INFO | `DP=<integer>` total read depth at the variant **start** position used for depth lookup |
| FORMAT | Fixed string `GT:AD:HF` |
| Sample | `GT:AD:HF` with **GT** `1` for called alternate, **AD** = alternate **allele read count** (supporting reads), **HF** = `AD / DP` at that position (heteroplasmic fraction, 0–1 float).|

Example (Vcf):

```text
##fileformat=VCFv4.2
##reference=chrM
##contig=<ID=chrM,length=16569>
##INFO=<ID=DP,Number=1,Type=Integer,Description="Read Depth">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=AD,Number=1,Type=Integer,Description="Allele Depth">
##FORMAT=<ID=HF,Number=1,Type=Float,Description="Heteroplasmic Frequency">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	HG002
chrM	263	.	A	G	.	.	DP=1792	GT:AD:HF	1:1792:1
chrM	309	.	C	CCT	.	.	DP=1752	GT:AD:HF	1:1229:0.701484
chrM	310	.	T	C	.	.	DP=1752	GT:AD:HF	1:1636:0.93378997
chrM	456	.	C	T	.	.	DP=1753	GT:AD:HF	1:1709:0.9749002
chrM	457	.	C	T	.	.	DP=1753	GT:AD:HF	1:19:0.010838563
chrM	750	.	A	G	.	.	DP=1825	GT:AD:HF	1:1815:0.99452055
...
```

### Binary matrix for Presence of variants in each read (.csv)
- Rows: variant identifiers; columns: read IDs; values encode per-read support (see table above). Three files: before the strand-bias and permutation filters (`.raw_matrix.csv`), the PASS records of the VCF (`.matrix.csv`) and all of its records (`.evidence_matrix.csv`).

Example (read matrix):

```text
variant,m64011_190830_220126/100204788/ccs,m64011_190830_220126/100206196/ccs, ...
m.13376T>C,0,1,...
m.15175C>T,1,1,...
```

### Assembly Files (.fasta)
- Primary mitochondrial genome sequence
- Represents the major haplotype
- Can be used for phylogenetic analysis

Example (assembly fasta)
```text
>HG002 
TAACCACTCACGGGAGCTCTCCATGCATTTGGTATTTTCGTCTGGGGGGTATGCACGCGA
TAGCATTGCGAGACGCTGGAGCCGGAGCACCCTATGTCGCAGTATCTGTCTTTGATTCCT
GCCTCATCCTATTATTTATCGCACCTACGTTCAATATTACAGGCGAACATACTTACTAAA
GTGTGTTAATTAATTAATGCTTGTAGGACATAATAATAACAATTGAATGTCTGCACAGCC
...
```

### Methylation Files (.bed)
- BED format with methylation sites
- Includes probability scores and coverage information
- Compatible with methylation analysis tools
### read-level methylation matrix (.csv)
- Element is the methylation likelihood of each CpG site

```text
##fileformat=BED
##haplotype=majorhaplotype
#CHROM	Ref_start	Ref_end	Asm_start	Asm_end	Motif	Mod_rate	Unmod_rate	Cov	Mod_count	Unmod_count
ChrM	33	34	11	12	CG	0.23796498905908095	0.7620350109409191	1828	435	1393
ChrM	61	62	39	40	CG	0.20044419766796223	0.7995558023320377	1801	361	1440
ChrM	78	79	56	57	CG	0.047592695074709465	0.9524073049252906	1807	86	1721
...
```

## Best Practices
### Data Preparation
1. Use whole-genome long-read data (>50X mitochondrial coverage)
- Use recent mitochondrial reference sequences (rCRS)
### Parameter Optimization
- Test different k-mer sizes for your specific dataset
- Adjust methylation thresholds based on your coverage and accuracy requirements
- Consider running multiple iterations with different parameters
### Quality Control
- Check the number of reads filtered as NUMTs vs. genuine mitochondrial
- Verify graph connectivity and complexity
- Validate variant calls against known mitochondrial polymorphisms

## Troubleshooting
### Common Issues
#### Low mitochondrial read count after filtering
- Check chromosome naming convention (chrM vs. MT vs. M)
- Verify input BAM contains mitochondrial reads
- Consider adjusting filtering parameters
    - increase parameter -f in Himito filter
#### Graph construction fails
- Check reference genome format and completeness
- Check reference genome naming convention
- Ensure sufficient coverage of mitochondrial genome
- Try different k-mer sizes
#### No variants called
- Verify graph file integrity
- Check reference file is identical to the Himito Build process
- Consider lowering variant calling thresholds
#### Too many false positive (e.g. short indels)
- Adjust parameter --heteroplasmic-frequency-threshold to a larger value (e.g. 0.9 or 0.95)
- Adjust parameter --p-value-threshold to a smaller value (e.g. 0.00001)

## Getting Help
For additional support: Please submit an issue in the Himito GitHub repository

## Citation
The preprint is coming soon...


<p align="center">
<img src="https://github.com/user-attachments/assets/3129d44f-f69a-4491-a0cf-29fab5ee88a9" alt="logo" style="width: 30%; height: auto;">
</p>

# Himito

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.21522816-blue?style=flat&logo=zenodo)](https://doi.org/10.5281/zenodo.21522816)
[![bioRxiv](https://img.shields.io/badge/bioRxiv-10.1101%2F2025.11.03.686348-blue)](https://doi.org/10.1101/2025.11.03.686348)

Building Mitochondrial anchor-based graphical genome from long reads. Filter Numts reads, assemble major haplotypes, call homoplasmic and heteroplasmic variants, analyze methylation signals

## Documentation
[User Guide](https://github.com/broadinstitute/Himito/blob/main/docs/User_guide.md)

## Installation

### Standard install

**Rust:**
```bash
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
source "$HOME/.cargo/env"
```

**System dependencies** (needed to compile `rust-htslib`):
```bash
# Debian/Ubuntu
sudo apt-get install -y build-essential cmake pkg-config libssl-dev libclang-dev zlib1g-dev
```

**Build Himito from source:**
```bash
git clone https://github.com/broadinstitute/Himito.git
cd Himito
cargo build --release
```

### Restricted network environments (incl. China)

If GitHub, Docker Hub, or `crates.io` are slow or unreachable, use the **Zenodo source archive**, Cargo/rustup mirrors, or an offline `cargo build --offline` workflow. See **[Installation in restricted network environments](docs/install_restricted_network.md)**.

## Usage
### Quick start (Filter-Build-Asm-Call-Methyl)
```
./target/release/Himito quick-start -i <lrWGS.bam> \
                                    -o <output_prefix> \
                                    -r <rCRS.fa> \
                                    -s <HG002> \
                                    -d pacbio

```
If you are analyzing high coverage samples, remember to set ```--maximal-mt-depth``` to a reasonable number. -d accepts: pacbio (default), ont-r9, ont-r10, ont-denoised

`-h` lists only the common options of `quick-start`, `call` and `lineage`. The tuning
options (for example `-k`, `-v`, `--p-value-threshold`, `--permutation-rounds`) still work
but are listed only by `--help`. The full help text of each command is kept in
[`docs/cli/`](docs/cli/).

`quick-start` and `call` left-align indels by default; `--no-left-align` keeps the graph's
indel spellings. See [call variants from graph](#call-variants-from-graph-default-for-pacbio) below.


## Details

### Filter NUMTs-derived reads
```
# filter NUMTs-derived reads
./target/release/Himito filter -i <input.bam> -c <chromosome in bam, e.g. "chrM"> -m <mt_output.bam> -n <numts_output.bam>
```

### Update: Denoise ONT reads before graph construction
For ONT R9 and R10 data, we recommend denoising reads before graph construction. With `-d ont-denoised`, Himito skips permutation testing for SNVs and still tests eligible indels. SNVs remain available as co-occurrence partners for indels. The caller still checks allele count, frequency and strand bias. With a BAM, it drops strand-biased SNVs below 10% heteroplasmy. Use this preset only for graphs built from denoised reads.

With `-d ont-denoised`, `quick-start` and `call --bam` use Q20 or higher bases from the original BAM to recount SNVs after graph filtering. Use `--snv-min-base-quality 30` for Q30 or `--snv-min-base-quality 0` for graph counts. PacBio and raw ONT retain graph counts by default. Without a BAM, `call` uses graph counts and rejects explicit positive cutoffs.

The recount updates SNV DP, AD and HF, and reapplies the configured HF floor (1% by default for ONT). Only aligned A/C/G/T bases with known qualifying quality contribute. If the BAM has no base qualities, or the reference name is not one of its contigs, Himito prints a warning and keeps graph counts. Graph discovery, indel counts and per-read genotype scoring are unchanged. The graph allele-count threshold applies before recounting. A high cutoff can reduce sensitivity at low coverage.

```
./target/release/Himito denoise -i <mt_output_bam> -r <NC_012920.1.fasta> -d <ont-r10/ont-r9> -o <denoised_bam> 
```

### build Himito graph
```
# construct graph
./target/release/Himito build -i <mt_output.bam> -k <kmer_size> -r <NC_012920.1.fasta> -o <output.gfa>

```
### (Optional) Prune the Himito graph using paired srWGS data
The graph served as the foundation for downstream assembly, variant calling and methylation analysis.

If you have paired short reads data, you can refine the graph by using ```Himito correct```.

```Himito correct``` trims graph paths according to the occurrence counts of path kmers in the paired srWGS data. We recommend to first subset the srWGS BAM file to reads aligned to chrM, then compressed these reads into a [msBWT](https://github.com/HudsonAlpha/rust-msbwt).
```
msbwt2-build -o sr_msbwt.npy <srWGS.chrM.fasta.gz>
./target/release/Himito correct -g <output.gfa> -b <bwt_file, e.g. sr_msbwt.npy> -o <corrected.gfa> -m <minimal_supporting_sr> -q <query_length, should be less than short read length>
```
### Downstream analysis
#### call variants from graph, default for pacbio.
```
./target/release/Himito call -g <output.gfa> -r <NC_012920.1.fasta> -s <sampleid> -d <data_type> -o <output.vcf> -b <raw_mt.bam>
```

`-b/--bam` takes the raw (pre-denoise) BAM of the same reads. `--input-bam` is accepted as an alias.
ONT and PacBio use graph ALT counts, depth and read genotypes for calling,
permutation filtering and `<output>.raw_matrix.csv`. The BAM supplies strand
information and a targeted recheck of strand-flagged indels. After permutation
filtering, Himito re-genotypes retained sites and any linkage candidates
from the BAM. It rechecks linkage before writing `<output>.matrix.csv` (PASS records)
and `<output>.evidence_matrix.csv` (every record).
Linkage rescue of low-frequency SNVs is on by default for the ONT data types
(`call` needs `--bam` for it) and off for PacBio. `--linkage-rescue` turns it on
for PacBio and `--no-linkage-rescue` turns it off for ONT. If a sample may be
contaminated, rescue also recovers the contaminant's alleles; add
`--flag-second-haplotype` or `--no-linkage-rescue` in that case.
The VCF INFO flag `LINKAGE_RESCUED` marks SNVs added or promoted to PASS by
rescue. `LINK` records the partner allele and log10 p-value.
Ambiguous BAM genotypes are missing. VCF counts can therefore differ
from counts in the final matrix.
Without a BAM, both matrices come from the graph and BAM-based filters and
linkage rescue are unavailable.
The strand-bias action, permutation mode and genotyping gates are set by the data type.

Indels are left-aligned against the reference by default, the way `bcftools norm`
does, so that equivalent spellings of one event in a homopolymer or tandem repeat
collapse into a single record with their supporting reads pooled. Pass `--no-left-align`
to keep the graph's indel spellings instead.

This changes the reported POS/REF/ALT, AC and HF of indels, and the variant names used
as row labels in the output matrix, so it also shifts the coordinates seen by downstream
lineage analysis. The VCF records it with a `##HimitoNormalization=left-aligned` header
line. An indel that would shift past the start of the reference stops there rather than
wrapping around the circular origin. Note that graphs built by `Himito build` already
carry left-anchored indel CIGARs in practice, so on such graphs left-alignment is a
guarantee rather than a transformation and typically changes nothing.
#### extract major haplotype from graph
```
./target/release/Himito asm -g <output.gfa>  -o <output.majorhaplotpe.fasta> -s <header string, e.g. "HG002 major haplotype">
```

#### call methylation signals
```
./target/release/Himito methyl -g <output.annotated.gfa> -p <min_prob> -b <mt_test.bam> -o <methyl.bed>
```
#### enumerate all possible haplotypes within windows (deprecated)
```
./target/release/Himito minorhap -g <output.gfa> -o <output.allhaplotype.fasta> -s <sample_id>
```

### July 14th 2026 Updates: Mitochondrial lineage inference (Under-construction)

Himito includes a new function for inferring mitochondrial mutation history from heteroplasmic variants given the Infinite Sites assumption (ISA) that every variant can only mutate once and will exist on the lineage over the lifetime. 

Given a Himito read–variant matrix (`<prefix>.matrix.csv` from `call`) and the corresponding VCF, the `lineage` command filters to informative heteroplasmic sites, deduplicates reads into haplotypes, and runs an MCMC search over mutation trees and identify a ML tree (algorithm adapted from SCITE, Kuipers J et al. Single-cell sequencing data reveals widespread recurrence and loss of mutational hits in the life histories of tumorus. Genome Research 2017; 27:1885-1894.). The initial tree is a Neighbor–Joining tree constructed from reads instead of a random tree though. Sequencing errors are modeled with false-positive and false-negative rates preset by `-d` (pacbio 0.005 / 0.05, ONT 0.005 / 0.02) and set with `--fp-rate` / `--fn-rate`. 

By default, lineage inference uses heteroplasmic SNVs with HF in `[0.01, 0.95)`. Add `--include-non-snvs` to search over indels and other alleles; `--collapse-hp` additionally merges equivalent homopolymer tract spellings and requires `--include-non-snvs`. All cleaned read haplotypes, including singletons, appear in the haplotype map and lineage tree. The three-read threshold applies only to raw haplotypes used for the optional NJ seed and its diagnostics.

The exported cleaned matrix also includes homoplasmic alleles (HF ≥ 0.95) as all-`1` rows. With a VCF, these are PASS alleles from the VCF, including alleles absent from the input matrix. Without a VCF, they are inferred from covered matrix calls with at least two ALT calls. The homoplasmy cutoff is independent of `--max-hf`. These rows annotate the sample and do not enter the mutation tree, haplotype map or co-occurrence calculations. When no informative variants remain, the command still writes a root-only mutation tree and keeps all input reads. Non-homoplasmic input rows are exported as all-`0` placeholders in that case; the zeros indicate that no genotype was inferred.

The imputed read–variant matrix `<prefix>.cleaned_matrix_all_variants.csv` contains only SNVs and uses PASS records when a VCF is supplied. With `--include-non-snvs`, `<prefix>.cleaned_matrix_including_non_snvs.csv` also records the alleles used for the experimental tree.

```
./target/release/Himito lineage -m <prefix>.matrix.csv \
                                 -v <output.vcf> \
                                 -o <output_prefix> \
                                 --min-hf 0.01 \
                                 --max-hf 0.95
```

For `--collapse-hp` or several samples, pass `<prefix>.evidence_matrix.csv` instead, with the VCF.

Outputs include the mutation tree, the read-level Newick tree, and `<output_prefix>.cleaned_haplotype_map.tsv`. This map replaces the separate molecule summary. Each row gives `haplotype_id`, `n_mutations`, `n_reads`, comma-separated supporting read names (`read_name`), and comma-separated `variants` in matrix order. An ancestral haplotype has an empty variant list. A synthetic `Hroot` has zero reads. `<output_prefix>.raw_variant_cooccurrence.tsv` uses pre-imputation genotypes for reads callable at both sites. `<output_prefix>.variant_cooccurrence.tsv` uses imputed genotypes for the same variant pairs. `--debug` also writes `<output_prefix>.raw_haplotype_map.tsv`.

Three diagnostic files are always written:

- `<output_prefix>.imputation_summary.json`: final log likelihood, configured global and effective per-variant error rates, and counts of observed REF/ALT changes and missing-call fills. Changes are reported separately for SCITE, homoplasmic annotations, and zero placeholders. VCF-only rows are counted separately from missing cells in existing rows. SCITE rows are compared to the pre-search matrix (after tract collapse when enabled); annotation rows use the original matrix when available. These are comparisons to observed calls, not accuracy estimates.
- `<output_prefix>.four_gamete_violations.tsv`: pairs with all four gametes among the raw haplotypes eligible for NJ. Missing calls are ignored.
- `<output_prefix>.tree_comparison.tsv`: the number and fraction of mutations whose parent changed between the NJ-derived mutation seed and the final tree, plus their log likelihoods and gain. When NJ is unavailable, the distance and seed likelihood are `NA`.

`lineage` shows `-m -v -d -o --min-hf --max-hf --include-non-snvs` in `-h`; the error-rate, MCMC and `--debug`
options are listed by `--help`.

To Do: add posteriors, convergence and confidence metrics.

version 1.0

struct RuntimeAttr {
    Float? mem_gb
    Int? cpu_cores
    Int? disk_gb
    Int? boot_disk_gb
    Int? preemptible_tries
    Int? max_retries
}

workflow AnnotateMitoVEP {
    meta {
        description: "Annotate mitochondrial variants with Ensembl VEP. Himito and GATK call chrM (or M); the GRCh38/GRCh37 VEP cache annotates that sequence only when it is named MT, using the vertebrate mitochondrial genetic code for the 13 protein-coding genes. This workflow subsets the mitochondrial contig, left-aligns alleles against that sequence, runs VEP, and writes the annotated VCF back on the original contig name so heteroplasmy FORMAT fields still match the input. Variants that cross the artificial break at the origin of the circular molecule are annotated on the linear cache sequence."
    }

    parameter_meta {
        vcf: "Mitochondrial or genome VCF. Uncompressed and bgzipped input are both accepted. Contig must be chrM, chrMT, MT, or M unless mito_contig is set."
        vcf_idx: "Tabix index for a bgzipped VCF. Required only to avoid recompressing a large genome VCF before subsetting."
        ref_fa: "Reference FASTA used to call the VCF. The mitochondrial record is extracted and renamed to MT for VEP. GRCh38 chrM and rCRS are the same sequence as the Ensembl MT cache."
        ref_fai: "Index for ref_fa (.fai)."
        ref_gzi: "Block index for a bgzipped ref_fa (.gzi). Required when ref_fa is gzipped."
        ref_vep_cache: "Ensembl VEP cache tarball (homo_sapiens_vep_<release>_GRCh38.tar.gz or the merged cache). The release must match vep_docker."
        prefix: "Basename for output files."
        mito_contig: "Chromosome on the VCF data lines. Default: a known mitochondrial name in the body (chrM, chrMT, MT, M, NC_012920.1), then the same names in the ##contig header, then the only chromosome in a single-contig VCF. Himito writes CHROM=chrM even when ##contig is the FASTA sequence name."
        ref_mito_contig: "FASTA sequence to extract when it differs from the VCF chromosome. Default: the VCF chromosome if the FASTA has it, otherwise the ##contig or ##reference name that is present in the FASTA index."
        genome_build: "VEP --assembly value. Must match the cache (GRCh38 or GRCh37)."
        species: "Cache species directory name."
        normalize_vcf: "Left-align and split multiallelics with bcftools norm before VEP. Split only; separate biallelic Himito records are not merged. A true multiallelic row is split, and a Number=1 AD or HF value is copied onto each row."
        normalize_check_ref: "bcftools norm --check-ref mode: w (warn), e (exit), x (drop mismatches), s (set REF from the FASTA)."
        use_merged_cache: "Pass VEP --merged. Set true for the merged Ensembl/RefSeq cache used by AnnotateVEP.wdl. Leave false for the standard Ensembl-only cache tarball."
        extra_view_args: "Extra bcftools view arguments applied when subsetting, for example -i 'FORMAT/HF>=0.01'."
        extra_vep_args: "Extra arguments appended to the VEP command."
        vep_fork: "VEP --fork value. Values above 1 are passed through; 1 runs a single process."
        vep_executable: "VEP executable on PATH inside vep_docker."
        utils_docker: "Image with bcftools, samtools, bgzip, and tabix."
        vep_docker: "Ensembl VEP image whose release matches ref_vep_cache, for example ensemblorg/ensembl-vep:release_115.0. The image must provide vep, perl, gzip, bgzip, and tabix."
    }

    input {
        File vcf
        File? vcf_idx
        File ref_fa
        File ref_fai
        File? ref_gzi
        File ref_vep_cache
        String prefix

        String? mito_contig
        String? ref_mito_contig
        String genome_build = "GRCh38"
        String species = "homo_sapiens"
        Boolean normalize_vcf = true
        String normalize_check_ref = "w"
        Boolean use_merged_cache = false
        String? extra_view_args
        String extra_vep_args = ""
        Int vep_fork = 1
        String vep_executable = "vep"

        String utils_docker
        String vep_docker

        RuntimeAttr? runtime_attr_prepare
        RuntimeAttr? runtime_attr_vep
    }

    call PrepareMitoVcf {
        input:
            vcf = vcf,
            vcf_idx = vcf_idx,
            ref_fa = ref_fa,
            ref_fai = ref_fai,
            ref_gzi = ref_gzi,
            prefix = prefix,
            mito_contig = mito_contig,
            ref_mito_contig = ref_mito_contig,
            normalize_vcf = normalize_vcf,
            normalize_check_ref = normalize_check_ref,
            extra_view_args = extra_view_args,
            docker = utils_docker,
            runtime_attr_override = runtime_attr_prepare
    }

    call VepAnnotate {
        input:
            vcf = PrepareMitoVcf.for_vep_vcf,
            ref_fa_gz = PrepareMitoVcf.mito_fa,
            ref_fai_gz = PrepareMitoVcf.mito_fai,
            ref_gzi = PrepareMitoVcf.mito_gzi,
            ref_vep_cache = ref_vep_cache,
            original_contig = PrepareMitoVcf.original_contig,
            prefix = prefix,
            genome_build = genome_build,
            species = species,
            use_merged_cache = use_merged_cache,
            extra_vep_args = extra_vep_args,
            vep_fork = vep_fork,
            vep_executable = vep_executable,
            docker = vep_docker,
            runtime_attr_override = runtime_attr_vep
    }

    output {
        String source_contig = PrepareMitoVcf.original_contig
        File annotated_vcf = VepAnnotate.annotated_vcf
        File annotated_vcf_idx = VepAnnotate.annotated_vcf_idx
        File annotations_tsv = VepAnnotate.annotations_tsv
        File vep_summary = VepAnnotate.vep_summary
        File vep_warnings = VepAnnotate.vep_warnings
    }
}

task PrepareMitoVcf {
    meta {
        description: "Subset the mitochondrial contig, rename it to MT, and left-align alleles on that sequence."
    }

    input {
        File vcf
        File? vcf_idx
        File ref_fa
        File ref_fai
        File? ref_gzi
        String prefix
        String? mito_contig
        String? ref_mito_contig
        Boolean normalize_vcf = true
        String normalize_check_ref = "w"
        String? extra_view_args
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        # bcftools spills intermediates under TMPDIR; the default /tmp is too small on some workers.
        export TMPDIR="$PWD/tmp"
        mkdir -p "$TMPDIR"

        # Optional files are interpolated only in the branch that has them.
        # Referencing an unset File in the command string fails workflow evaluation.
        ~{if defined(vcf_idx) then "ln -sfn \"" + vcf + "\" input.vcf.gz\nln -sfn \"" + vcf_idx + "\" input.vcf.gz.tbi\ninvcf=input.vcf.gz" else "bcftools view -Oz -o input.vcf.gz \"" + vcf + "\"\nbcftools index -t input.vcf.gz\ninvcf=input.vcf.gz"}

        fa_base=$(basename "~{ref_fa}")
        ln -sfn "~{ref_fa}" "$fa_base"
        ln -sfn "~{ref_fai}" "$${fa_base}.fai"
        gzi_path="~{if defined(ref_gzi) then ref_gzi else ""}"
        if [[ "$fa_base" == *.gz ]]; then
            if [ -z "$gzi_path" ]; then
                echo "ref_fa is gzipped; pass ref_gzi so samtools can extract the mitochondrial contig." >&2
                exit 1
            fi
            ln -sfn "$gzi_path" "$${fa_base}.gzi"
        fi

        header=$(bcftools view -h "$invcf")
        header_contigs=$(printf '%s\n' "$header" | sed -n 's/^##contig=<ID=\([^,>]*\).*/\1/p')
        ref_header=$(printf '%s\n' "$header" | awk 'sub(/^##reference=/, "") { print; exit }')
        body_chroms=$(bcftools query -f '%CHROM\n' "$invcf" | sort -u)

        # Do not pipe into grep -q. With pipefail, grep exits at the first hit and the
        # writer gets SIGPIPE, so a real ##contig=<ID=chrM,...> line in a long header
        # is reported as missing. A here-string has no pipe.
        choose_known() {
            local candidate
            for candidate in chrM chrMT MT M NC_012920.1 NC_012920 NC_001807.4 J01415.2; do
                if grep -Fxq "$candidate" <<< "$1"; then
                    printf '%s\n' "$candidate"
                    return 0
                fi
            done
            return 1
        }
        in_fai() {
            awk -v id="$1" 'BEGIN { found = 0 } $1 == id { found = 1 } END { exit !found }' "$${fa_base}.fai"
        }

        requested="~{if defined(mito_contig) then mito_contig else ""}"
        if [ -n "$requested" ]; then
            src="$requested"
        else
            src=$(choose_known "$body_chroms" || true)
            if [ -z "$src" ]; then
                src=$(choose_known "$header_contigs" || true)
            fi
            if [ -z "$src" ]; then
                nbody=$(printf '%s\n' "$body_chroms" | sed '/^$/d' | wc -l | tr -d ' ')
                nhead=$(printf '%s\n' "$header_contigs" | sed '/^$/d' | wc -l | tr -d ' ')
                if [ "$nbody" -eq 1 ]; then
                    src=$(printf '%s\n' "$body_chroms" | sed '/^$/d')
                elif [ "$nhead" -eq 1 ]; then
                    src=$(printf '%s\n' "$header_contigs" | sed '/^$/d')
                fi
            fi
        fi
        if [ -z "$src" ]; then
            echo "No mitochondrial chromosome found in the VCF. Set mito_contig to the CHROM value." >&2
            echo "Header ##contig IDs:" >&2
            printf '%s\n' "$header_contigs" >&2
            echo "Chromosomes on data lines:" >&2
            printf '%s\n' "$body_chroms" >&2
            exit 1
        fi
        printf '%s\n' "$src" > original_contig.txt

        ref_requested="~{if defined(ref_mito_contig) then ref_mito_contig else ""}"
        if [ -n "$ref_requested" ]; then
            ref_contig="$ref_requested"
        elif in_fai "$src"; then
            ref_contig="$src"
        else
            ref_contig=""
            while IFS= read -r name; do
                if [ -n "$name" ] && in_fai "$name"; then
                    ref_contig="$name"
                    break
                fi
            done <<< "$header_contigs"
            if [ -z "$ref_contig" ] && [ -n "$ref_header" ] && in_fai "$ref_header"; then
                ref_contig="$ref_header"
            fi
            if [ -z "$ref_contig" ]; then
                for candidate in chrM chrMT MT M NC_012920.1 NC_012920 NC_001807.4 J01415.2; do
                    if in_fai "$candidate"; then
                        ref_contig="$candidate"
                        break
                    fi
                done
            fi
        fi
        if [ -z "$ref_contig" ]; then
            echo "No mitochondrial sequence in the reference FASTA for VCF chromosome $${src}. Set ref_mito_contig." >&2
            echo "FASTA sequence names:" >&2
            awk '{ print $1 }' "$${fa_base}.fai" | head -n 20 >&2
            exit 1
        fi
        echo "VCF chromosome $${src}; reference sequence $${ref_contig}."

        samtools faidx "$fa_base" "$ref_contig" \
            | awk 'NR==1 { sub(/^>[^[:space:]]+/, ">MT") } { print }' \
            | bgzip -c > "~{prefix}.mt.fa.gz"
        samtools faidx "~{prefix}.mt.fa.gz"
        nrec=$(gzip -dc "~{prefix}.mt.fa.gz" | grep -c '^>')
        if [ "$nrec" -ne 1 ]; then
            echo "Expected one mitochondrial FASTA record named MT, found $${nrec}." >&2
            exit 1
        fi
        mt_len=$(cut -f2 "~{prefix}.mt.fa.gz.fai")
        echo "Annotating VCF chromosome $${src} against reference $${ref_contig} (length $${mt_len})."

        # Filter on the CHROM column and rename it to MT in the same pass. bcftools -t and
        # --rename-chrs only see ##contig IDs. Himito writes CHROM=chrM while ##contig is
        # the FASTA sequence name, and bcftools rejects records whose CHROM is missing
        # from the header.
        filter_mito() {
            bcftools view --no-version ~{if defined(extra_view_args) then extra_view_args else ""} -Ov "$invcf" \
                | awk -v chrom="$src" -v len="$mt_len" 'BEGIN { OFS = "\t" }
                    /^##contig=<ID=/ { next }
                    /^#CHROM/ { printf "##contig=<ID=MT,length=%s>\n", len; print; next }
                    /^#/ { print; next }
                    $1 == chrom { $1 = "MT"; print }'
        }

        if [ "~{normalize_vcf}" = "true" ]; then
            # -m -any splits multiallelics. It does not join separate biallelic records,
            # so Himito AD/HF (one value per line) stay attached to their own alleles.
            filter_mito \
                | bcftools norm --no-version -f "~{prefix}.mt.fa.gz" -c "~{normalize_check_ref}" -m -any -Ou \
                | bcftools view --no-version -Oz -o "~{prefix}.for_vep.vcf.gz"
        else
            filter_mito \
                | bcftools view --no-version -Oz -o "~{prefix}.for_vep.vcf.gz"
        fi
        bcftools index -t "~{prefix}.for_vep.vcf.gz"

        n=$(bcftools view -H "~{prefix}.for_vep.vcf.gz" | wc -l)
        echo "Sites passed to VEP: $${n}"
    >>>

    output {
        File for_vep_vcf = "~{prefix}.for_vep.vcf.gz"
        File for_vep_vcf_idx = "~{prefix}.for_vep.vcf.gz.tbi"
        File mito_fa = "~{prefix}.mt.fa.gz"
        File mito_fai = "~{prefix}.mt.fa.gz.fai"
        File mito_gzi = "~{prefix}.mt.fa.gz.gzi"
        String original_contig = read_string("original_contig.txt")
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 2,
        mem_gb: 4,
        disk_gb: ceil(size(vcf, "GB") + size(ref_fa, "GB")) + 20,
        boot_disk_gb: 10,
        preemptible_tries: 1,
        max_retries: 1
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu: select_first([runtime_attr.cpu_cores, default_attr.cpu_cores])
        memory: select_first([runtime_attr.mem_gb, default_attr.mem_gb]) + " GiB"
        disks: "local-disk " + select_first([runtime_attr.disk_gb, default_attr.disk_gb]) + " SSD"
        bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb, default_attr.boot_disk_gb])
        preemptible: select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries: select_first([runtime_attr.max_retries, default_attr.max_retries])
        docker: docker
    }
}

task VepAnnotate {
    meta {
        description: "Run Ensembl VEP offline on an MT-named mitochondrial VCF and restore the original contig name."
    }

    input {
        File vcf
        File ref_fa_gz
        File ref_fai_gz
        File ref_gzi
        File ref_vep_cache
        String original_contig
        String prefix
        String genome_build
        String species
        Boolean use_merged_cache
        String extra_vep_args
        Int vep_fork
        String vep_executable
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        export TMPDIR="$PWD/tmp"
        mkdir -p "$TMPDIR" cache

        ln -sfn "~{ref_fa_gz}" mt.fa.gz
        ln -sfn "~{ref_fai_gz}" mt.fa.gz.fai
        ln -sfn "~{ref_gzi}" mt.fa.gz.gzi
        ln -sfn "~{vcf}" input.vcf.gz

        tar -xzf "~{ref_vep_cache}" -C cache
        species_dir=$(find cache -type d -name "~{species}" -print -quit)
        if [ -z "$species_dir" ]; then
            echo "VEP cache tarball has no ~{species} directory." >&2
            find cache -maxdepth 4 -type d | head -n 50 >&2
            exit 1
        fi
        dir_cache=$(dirname "$species_dir")

        merged_flag=""
        if [ "~{use_merged_cache}" = "true" ]; then
            merged_flag="--merged"
        fi
        fork_flag=""
        if [ "~{vep_fork}" -gt 1 ]; then
            fork_flag="--fork ~{vep_fork}"
        fi

        set +e
        "~{vep_executable}" \
            --format vcf \
            --vcf \
            --compress_output bgzip \
            --force_overwrite \
            --cache \
            --offline \
            --assembly "~{genome_build}" \
            --species "~{species}" \
            --fasta mt.fa.gz \
            --dir_cache "$dir_cache" \
            --everything \
            --allele_number \
            --minimal \
            --flag_pick \
            --stats_text \
            --stats_file "~{prefix}.vep.summary.txt" \
            --warning_file "~{prefix}.vep.warnings.txt" \
            $merged_flag \
            $fork_flag \
            ~{extra_vep_args} \
            -i input.vcf.gz \
            -o "~{prefix}.vep.raw.vcf" \
            > "~{prefix}.vep.stdout.txt" \
            2> "~{prefix}.vep.stderr.txt"
        status=$?
        set -e
        cat "~{prefix}.vep.stderr.txt" >&2
        cat "~{prefix}.vep.stdout.txt"
        if [ "$status" -ne 0 ]; then
            exit "$status"
        fi

        if [ ! -f "~{prefix}.vep.summary.txt" ]; then
            summary=$(find . -maxdepth 1 \( -name '*summary*' -o -name '*_stats.txt' \) -print -quit || true)
            if [ -n "$summary" ]; then
                cp "$summary" "~{prefix}.vep.summary.txt"
            else
                echo "VEP did not write a summary file." > "~{prefix}.vep.summary.txt"
            fi
        fi
        touch "~{prefix}.vep.warnings.txt"

        if [ -f "~{prefix}.vep.raw.vcf.gz" ]; then
            raw_vcf="~{prefix}.vep.raw.vcf.gz"
        elif [ -f "~{prefix}.vep.raw.vcf" ]; then
            bgzip -c "~{prefix}.vep.raw.vcf" > "~{prefix}.vep.raw.vcf.gz"
            raw_vcf="~{prefix}.vep.raw.vcf.gz"
        else
            echo "VEP did not write ~{prefix}.vep.raw.vcf.gz" >&2
            exit 1
        fi

        # One TSV row per CSQ record. Genotypes stay in the VCF; CSQ is allele-level.
        perl - "~{original_contig}" "$raw_vcf" "~{prefix}.vep.uncompressed.vcf" "~{prefix}.vep.tsv" << 'PERL'
use strict;
use warnings;

my ($orig, $vcf_in, $vcf_out, $tsv_out) = @ARGV;
die "original contig name is empty\n" if !defined $orig || $orig eq "";

open(my $in, "-|", "gzip", "-dc", $vcf_in) or die "gzip: $!";
open(my $vcf, ">", $vcf_out) or die $!;
open(my $tsv, ">", $tsv_out) or die $!;

my @csq_fields;
my $wrote_header = 0;
my $n_data = 0;
my $n_csq = 0;

while (<$in>) {
    if (/^##INFO=<ID=CSQ,.*Format: ([^">]+)/) {
        @csq_fields = split /\|/, $1;
    }
    if (/^##contig=<ID=MT,/) {
        s/^##contig=<ID=MT,/##contig=<ID=$orig,/;
    } elsif (/^MT\t/) {
        s/^MT\t/$orig\t/;
    }
    print $vcf $_;

    if (/^#CHROM\b/ && !$wrote_header) {
        my @head = qw(CHROM POS ID REF ALT QUAL FILTER);
        push @head, @csq_fields if @csq_fields;
        print $tsv join("\t", @head), "\n";
        $wrote_header = 1;
    }
    next if /^#/;

    chomp;
    my @cols = split /\t/, $_, -1;
    die "VCF data line has fewer than 8 columns\n" if @cols < 8;
    $n_data++;
    my @base = @cols[0..6];
    my ($csq) = $cols[7] =~ /(?:^|;)CSQ=([^;]*)/;
    my @empty = map { "" } @csq_fields;
    if (!defined $csq || $csq eq "") {
        print $tsv join("\t", @base, @empty), "\n";
        next;
    }
    for my $rec (split /,/, $csq) {
        my @vals = split /\|/, $rec, -1;
        print $tsv join("\t", @base, @vals), "\n";
        $n_csq++;
    }
}

if (!$wrote_header) {
    print $tsv join("\t", qw(CHROM POS ID REF ALT QUAL FILTER)), "\n";
}
print STDERR "VEP data lines: $n_data; consequence rows: $n_csq\n";
if ($n_data > 0 && !@csq_fields) {
    die "VEP wrote variants but no CSQ header. The cache does not cover this contig (it must be named MT).\n";
}
PERL

        bgzip -c "~{prefix}.vep.uncompressed.vcf" > "~{prefix}.vep.vcf.gz"
        tabix -p vcf "~{prefix}.vep.vcf.gz"
    >>>

    output {
        File annotated_vcf = "~{prefix}.vep.vcf.gz"
        File annotated_vcf_idx = "~{prefix}.vep.vcf.gz.tbi"
        File annotations_tsv = "~{prefix}.vep.tsv"
        File vep_summary = "~{prefix}.vep.summary.txt"
        File vep_warnings = "~{prefix}.vep.warnings.txt"
        File vep_stderr = "~{prefix}.vep.stderr.txt"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 2,
        mem_gb: 16,
        disk_gb: 3 * ceil(size(ref_vep_cache, "GB") + size(vcf, "GB") + size(ref_fa_gz, "GB")) + 30,
        boot_disk_gb: 10,
        preemptible_tries: 1,
        max_retries: 0
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu: select_first([runtime_attr.cpu_cores, default_attr.cpu_cores])
        memory: select_first([runtime_attr.mem_gb, default_attr.mem_gb]) + " GiB"
        disks: "local-disk " + select_first([runtime_attr.disk_gb, default_attr.disk_gb]) + " HDD"
        bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb, default_attr.boot_disk_gb])
        preemptible: select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries: select_first([runtime_attr.max_retries, default_attr.max_retries])
        docker: docker
    }
}

version 1.0

workflow Himito_cohort_tree_markers {
    meta {
        description: "Cohort mtDNA haplotype markers from Himito assemblies: merge the assemblies, build one Himito graph, call every variant unfiltered, build an IQ-TREE tree on the masked variable sites with constant-site counts, then root, date and cut the tree into clade markers. Writes a marker dosage VCF and a dosage VCF of every variant."
    }

    parameter_meta {
        assembly_fastas: "One Himito major-haplotype FASTA per sample (plain or .gz). The first record of each file is used."
        sample_ids: "Sample name for each FASTA, in the same order. Default: the file name without .fa/.fasta/.fna(.gz). Letters, digits, '_', '.', '-' only."
        reference_fa: "rCRS FASTA, the same one the assemblies were built against."
        tree_marker_script: "scripts/mito_tree_markers.py from the Himito repository."
        rsrs_fa: "Ancestral sequence in rCRS coordinates (16569 bases), e.g. rsrs.fasta of Haplogrep's phylotree-rsrs tree. Added as a tip to root the tree."
        haplogrep: "Haplogrep 3 table for the same sample names. Labels the markers, calibrates the cut, and roots the tree on L0 when rsrs_fa is absent."
        mask_bed: "Extra rCRS regions to keep out of the tree (BED)."
        cut_years: "Age of the cut. Default: the age of prefix_length-character haplogroups when haplogrep is given, else 10000."
        indels_in_tree: "Add confident indels and SVs to the tree alignment as presence/absence columns."
        min_carriers: "Smallest clade written as a marker."
        carrier_dosage: "DS of a carrier in the marker VCF: 1, or 2 for tools that expect a 0-2 scale."
        iqtree_model: "Substitution model. No +ASC: the constant sites are supplied with -fconst."
        iqtree_extra_args: "Extra IQ-TREE arguments; -fast keeps 12k tips tractable."
    }

    input {
        Array[File] assembly_fastas
        Array[String]? sample_ids
        File reference_fa
        File tree_marker_script
        String prefix

        File? rsrs_fa
        File? haplogrep
        File? mask_bed

        Int kmer_size = 21
        Boolean indels_in_tree = true
        Boolean keep_recurrent_sites = false
        Float max_site_missing = 0.05
        Float max_sample_missing = 0.05
        Int min_indel_carriers = 2

        String iqtree_model = "GTR+G"
        String iqtree_extra_args = "-fast"
        Int iqtree_cpu = 32
        Int iqtree_mem_gb = 64

        Float? cut_years
        Int prefix_length = 5
        Int min_carriers = 10
        Int carrier_dosage = 1

        String himito_docker = "us.gcr.io/broad-dsp-lrma/hangsuunc/himito-lineage-sim:d76cf4a"
        String iqtree_docker = "us.gcr.io/broad-dsp-lrma/hangsuunc/kalign_iqtree:v1"
    }

    call MergeAssemblies {
        input:
            fastas = assembly_fastas,
            sample_ids = select_first([sample_ids, []]),
            reference = reference_fa,
            prefix = prefix,
            docker = himito_docker
    }

    call BuildGraph {
        input:
            merged_fasta = MergeAssemblies.merged_fasta,
            reference = reference_fa,
            prefix = prefix,
            kmer_size = kmer_size,
            docker = himito_docker
    }

    call CallVariants {
        input:
            graph = BuildGraph.graph,
            reference = reference_fa,
            prefix = prefix,
            kmer_size = kmer_size,
            docker = himito_docker
    }

    call TreeAlignment {
        input:
            matrix = CallVariants.matrix,
            reference = reference_fa,
            script = tree_marker_script,
            rsrs = rsrs_fa,
            mask_bed = mask_bed,
            prefix = prefix,
            indels_in_tree = indels_in_tree,
            keep_recurrent_sites = keep_recurrent_sites,
            max_site_missing = max_site_missing,
            max_sample_missing = max_sample_missing,
            min_indel_carriers = min_indel_carriers,
            docker = himito_docker
    }

    call IQtree {
        input:
            alignment = TreeAlignment.alignment,
            fconst = TreeAlignment.fconst,
            prefix = prefix,
            model = iqtree_model,
            extra_args = iqtree_extra_args,
            cpu = iqtree_cpu,
            mem_gb = iqtree_mem_gb,
            docker = iqtree_docker
    }

    call TreeMarkers {
        input:
            tree = IQtree.tree_file,
            stats = TreeAlignment.stats,
            alignment = TreeAlignment.alignment,
            matrix = CallVariants.matrix,
            reference = reference_fa,
            script = tree_marker_script,
            haplogrep = haplogrep,
            prefix = prefix,
            cut_years = cut_years,
            prefix_length = prefix_length,
            min_carriers = min_carriers,
            carrier_dosage = carrier_dosage,
            docker = himito_docker
    }

    output {
        File merged_fasta = MergeAssemblies.merged_fasta
        File sample_table = MergeAssemblies.sample_table
        File graph = BuildGraph.graph
        File cohort_vcf = CallVariants.vcf
        File variant_matrix = CallVariants.matrix

        File tree_alignment = TreeAlignment.alignment
        File tree_sites = TreeAlignment.sites
        File tree_columns = TreeAlignment.columns
        File tree_stats = TreeAlignment.stats
        File dropped_samples = TreeAlignment.dropped_samples
        File variant_dosage_vcf = TreeAlignment.variant_vcf
        File variant_dosage_vcf_tbi = TreeAlignment.variant_vcf_tbi

        File iqtree_tree = IQtree.tree_file
        File iqtree_report = IQtree.report_file
        File iqtree_log = IQtree.log_file

        File rooted_tree = TreeMarkers.rooted_tree
        File markers = TreeMarkers.markers
        File sample_markers = TreeMarkers.samples
        File cut_calibration = TreeMarkers.calibration
        File marker_dosage_vcf = TreeMarkers.dosage_vcf
        File marker_dosage_vcf_tbi = TreeMarkers.dosage_vcf_tbi
    }
}

task MergeAssemblies {
    meta {
        description: "One multi-FASTA with one record per sample, named by sample. Himito build uses the record name as the sequence name."
    }

    input {
        Array[File] fastas
        Array[String] sample_ids
        File reference
        String prefix
        String docker
    }

    Int disk_gb = 20 + ceil(size(fastas, "GB") * 3)

    command <<<
        set -euxo pipefail

        python3 - "~{write_lines(fastas)}" "~{write_lines(sample_ids)}" "~{reference}" "~{prefix}" <<'PYTHON'
import gzip
import os
import re
import sys

fasta_list, id_list, reference, prefix = sys.argv[1:5]
paths = [line.strip() for line in open(fasta_list) if line.strip()]
ids = [line.strip() for line in open(id_list) if line.strip()]
if ids and len(ids) != len(paths):
    sys.exit(f"{len(ids)} sample_ids for {len(paths)} FASTA files")


def first_record(path):
    opener = gzip.open if path.endswith(".gz") else open
    name, parts, extra = None, [], 0
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                if name is None:
                    name = line[1:].strip()
                else:
                    extra += 1
            elif name is not None and not extra:
                parts.append(line.strip())
    return name, "".join(parts), extra


reference_id = first_record(reference)[0].split()[0]
seen = {reference_id}
with open(f"{prefix}.fasta", "w") as out, open(f"{prefix}.samples.tsv", "w") as table:
    table.write("sample\tfile\toriginal_header\tlength\textra_records\n")
    for index, path in enumerate(paths):
        if ids:
            sample = ids[index]
        else:
            sample = re.sub(r"\.(fa|fasta|fna)(\.gz)?$", "", os.path.basename(path))
        # IQ-TREE rewrites other characters, which would break the join back to samples.
        if not re.fullmatch(r"[A-Za-z0-9_.\-]+", sample):
            sys.exit(f"sample name {sample!r} may only hold letters, digits, '_', '.', '-'")
        if sample in seen:
            sys.exit(f"sample name {sample!r} is repeated or equals the reference name")
        seen.add(sample)
        header, sequence, extra = first_record(path)
        if not sequence:
            sys.exit(f"{path} has no sequence")
        out.write(f">{sample}\n{sequence}\n")
        table.write(f"{sample}\t{os.path.basename(path)}\t{header}\t{len(sequence)}\t{extra}\n")
PYTHON
    >>>

    output {
        File merged_fasta = "~{prefix}.fasta"
        File sample_table = "~{prefix}.samples.tsv"
    }

    runtime {
        docker: docker
        memory: "4 GB"
        cpu: 1
        disks: "local-disk " + disk_gb + " HDD"
        preemptible: 2
        maxRetries: 1
    }
}

task BuildGraph {
    meta {
        description: "Himito anchor graph of all assemblies. --min-edge-reads 1 keeps alleles carried by a single assembly."
    }

    input {
        File merged_fasta
        File reference
        String prefix
        Int kmer_size
        String docker
        Int cpu = 8
        Int mem_gb = 32
    }

    Int disk_gb = 50 + ceil(size(merged_fasta, "GB") * 20)

    command <<<
        set -euxo pipefail

        # Himito build picks the reader from the extension.
        ln -s ~{merged_fasta} cohort_input.fasta
        /Himito/target/release/Himito build \
            -k ~{kmer_size} \
            -r ~{reference} \
            -i cohort_input.fasta \
            --min-edge-reads 1 \
            -o ~{prefix}.gfa
    >>>

    output {
        File graph = "~{prefix}.gfa"
    }

    runtime {
        docker: docker
        memory: mem_gb + " GB"
        cpu: cpu
        disks: "local-disk " + disk_gb + " SSD"
        preemptible: 1
        maxRetries: 1
    }
}

task CallVariants {
    meta {
        description: "Every variant in the graph, with no filter: allele count 1 is kept (-m 0), no frequency floor (-v 0), no permutation test (-p 1 and -f 0 so nothing is admitted to it), no small-indel artifact flag."
    }

    input {
        File graph
        File reference
        String prefix
        Int kmer_size
        String docker
        Int cpu = 8
        Int mem_gb = 64
    }

    Int disk_gb = 50 + ceil(size(graph, "GB") * 5)

    command <<<
        set -euxo pipefail

        /Himito/target/release/Himito call \
            -g ~{graph} \
            -r ~{reference} \
            -k ~{kmer_size} \
            -s ~{prefix} \
            -d pacbio \
            -m 0 \
            -v 0 \
            -p 1 \
            -f 0 \
            --indel-false-threshold 0 \
            --threads ~{cpu} \
            -o ~{prefix}.vcf

        # With every filter off the two matrices are the same; keep one.
        cmp ~{prefix}.raw_matrix.csv ~{prefix}.matrix.csv
        rm ~{prefix}.raw_matrix.csv
    >>>

    output {
        File vcf = "~{prefix}.vcf"
        File matrix = "~{prefix}.matrix.csv"
    }

    runtime {
        docker: docker
        memory: mem_gb + " GB"
        cpu: cpu
        disks: "local-disk " + disk_gb + " SSD"
        preemptible: 1
        maxRetries: 1
    }
}

task TreeAlignment {
    meta {
        description: "Variable-site alignment for IQ-TREE with hotspot, repeat and low-confidence indel sites removed, the constant-site counts for -fconst, and a dosage VCF of every variant."
    }

    input {
        File matrix
        File reference
        File script
        File? rsrs
        File? mask_bed
        String prefix
        Boolean indels_in_tree
        Boolean keep_recurrent_sites
        Float max_site_missing
        Float max_sample_missing
        Int min_indel_carriers
        String docker
        Int mem_gb = 16
    }

    Int disk_gb = 50 + ceil(size(matrix, "GB") * 6)

    command <<<
        set -euxo pipefail

        python3 ~{script} alignment \
            --matrix ~{matrix} \
            --reference ~{reference} \
            --out ~{prefix}.tree \
            ~{"--rsrs " + rsrs} \
            ~{"--mask-bed " + mask_bed} \
            ~{true="--keep-recurrent" false="" keep_recurrent_sites} \
            --indels ~{true="confident" false="none" indels_in_tree} \
            --min-indel-carriers ~{min_indel_carriers} \
            --max-site-missing ~{max_site_missing} \
            --max-sample-missing ~{max_sample_missing} \
            --variant-vcf ~{prefix}.variants.dosage.vcf

        bgzip ~{prefix}.variants.dosage.vcf
        tabix -p vcf ~{prefix}.variants.dosage.vcf.gz
    >>>

    output {
        File alignment = "~{prefix}.tree.fasta"
        File fconst = "~{prefix}.tree.fconst.txt"
        File sites = "~{prefix}.tree.sites.tsv"
        File columns = "~{prefix}.tree.columns.tsv"
        File stats = "~{prefix}.tree.stats.json"
        File dropped_samples = "~{prefix}.tree.dropped_samples.tsv"
        File variant_vcf = "~{prefix}.variants.dosage.vcf.gz"
        File variant_vcf_tbi = "~{prefix}.variants.dosage.vcf.gz.tbi"
    }

    runtime {
        docker: docker
        memory: mem_gb + " GB"
        cpu: 2
        disks: "local-disk " + disk_gb + " HDD"
        preemptible: 2
        maxRetries: 1
    }
}

task IQtree {
    meta {
        description: "Maximum-likelihood tree on the variable sites. -fconst adds the constant A,C,G,T sites, so branch lengths are per site of the whole unmasked genome."
    }

    input {
        File alignment
        File fconst
        String prefix
        String model
        String extra_args
        Int cpu
        Int mem_gb
        String docker
    }

    command <<<
        set -euxo pipefail

        iqtree -s ~{alignment} \
               -m ~{model} \
               -fconst "$(tr -d '[:space:]' < ~{fconst})" \
               -nt ~{cpu} \
               -pre ~{prefix}_iqtree \
               ~{extra_args}
    >>>

    output {
        File report_file = "~{prefix}_iqtree.iqtree"
        File tree_file = "~{prefix}_iqtree.treefile"
        File log_file = "~{prefix}_iqtree.log"
    }

    # Not preemptible: a restart would begin the search again.
    runtime {
        docker: docker
        memory: mem_gb + " GB"
        cpu: cpu
        disks: "local-disk 100 SSD"
        preemptible: 0
        maxRetries: 0
    }
}

task TreeMarkers {
    meta {
        description: "Root the tree, count substitutions on each branch by parsimony, date nodes with rho, cut at one age and write the clade markers: dosage VCF, marker table with defining variants, and each sample's marker."
    }

    input {
        File tree
        File stats
        File alignment
        File matrix
        File reference
        File script
        File? haplogrep
        String prefix
        Float? cut_years
        Int prefix_length
        Int min_carriers
        Int carrier_dosage
        String docker
        Int mem_gb = 16
    }

    Int disk_gb = 50 + ceil(size(matrix, "GB") * 3)

    command <<<
        set -euxo pipefail

        python3 ~{script} markers \
            --tree ~{tree} \
            --stats ~{stats} \
            --alignment ~{alignment} \
            --matrix ~{matrix} \
            --reference ~{reference} \
            --out ~{prefix}.markers \
            ~{"--haplogrep " + haplogrep} \
            ~{"--cut-years " + cut_years} \
            --prefix-length ~{prefix_length} \
            --min-carriers ~{min_carriers} \
            --carrier-dosage ~{carrier_dosage}

        mv ~{prefix}.markers.dosage.vcf ~{prefix}.clade_markers.dosage.vcf
        bgzip ~{prefix}.clade_markers.dosage.vcf
        tabix -p vcf ~{prefix}.clade_markers.dosage.vcf.gz
    >>>

    output {
        File rooted_tree = "~{prefix}.markers.rooted.nwk"
        File markers = "~{prefix}.markers.markers.tsv"
        File samples = "~{prefix}.markers.samples.tsv"
        File calibration = "~{prefix}.markers.calibration.tsv"
        File dosage_vcf = "~{prefix}.clade_markers.dosage.vcf.gz"
        File dosage_vcf_tbi = "~{prefix}.clade_markers.dosage.vcf.gz.tbi"
    }

    runtime {
        docker: docker
        memory: mem_gb + " GB"
        cpu: 2
        disks: "local-disk " + disk_gb + " HDD"
        preemptible: 2
        maxRetries: 1
    }
}

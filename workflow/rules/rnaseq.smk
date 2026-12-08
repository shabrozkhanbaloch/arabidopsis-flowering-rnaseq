# Stage 2: RNA-seq, from public reads to differential expression.
#
#   download (MD5-checked) -> fastp (trim + QC) -> salmon (quantify) -> MultiQC
#   -> tximport + DESeq2 -> QC table, FLC positive control, figures
#
# Tool versions live in workflow/envs/*.yaml (run with --sdm conda).

import pandas as pd

RNA = config["rnaseq"]
SAMPLES = pd.read_csv(RNA["samples"], sep="\t", comment="#").set_index("sample", drop=False)
SAMPLE_IDS = list(SAMPLES.index)
DESEQ = "results/rnaseq/deseq2"
# The transcript FASTA downloads are declared in download.smk (same checksum logic as stage 1).


if RNA["fastq_source"] == "ena":

    rule fastq_download:
        """Download one gzipped FASTQ from ENA and check its MD5 against the sample sheet."""
        output:
            "resources/fastq/{sample}_{mate}.fastq.gz",
        wildcard_constraints:
            mate="1|2",
        params:
            url=lambda w: SAMPLES.loc[w.sample, f"fq{w.mate}_url"],
            md5=lambda w: SAMPLES.loc[w.sample, f"fq{w.mate}_md5"],
        log:
            "logs/fastq/{sample}_{mate}.log",
        retries: 3
        resources:
            downloads=1,    # limit parallel downloads with --resources downloads=N
        shell:
            """
            (curl -fsSL --retry 5 -o {output} {params.url}
             echo "{params.md5}  {output}" | md5sum -c -) > {log} 2>&1
            """

else:

    rule sra_download:
        """Download the SRA file of one run from the AWS open-data mirror and
        validate it (vdb-validate checks the checksums stored inside the file)."""
        output:
            temp("resources/sra/{run}.sra"),
        params:
            url="https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}",
        log:
            "logs/sra/{run}.log",
        retries: 3
        resources:
            downloads=1,
        conda:
            "../envs/rnaseq_cli.yaml"
        shell:
            "(curl -fsSL --retry 5 -o {output} {params.url} && vdb-validate {output}) > {log} 2>&1"

    rule fasterq_dump:
        """Convert the SRA file to paired FASTQ, check the number of read pairs
        against the sample sheet (from ENA), then compress."""
        input:
            lambda w: f"resources/sra/{SAMPLES.loc[w.sample, 'run']}.sra",
        output:
            r1="resources/fastq/{sample}_1.fastq.gz",
            r2="resources/fastq/{sample}_2.fastq.gz",
        params:
            run=lambda w: SAMPLES.loc[w.sample, "run"],
            pairs=lambda w: int(SAMPLES.loc[w.sample, "read_pairs"]),
            tmp="resources/fastq/tmp_{sample}",
        log:
            "logs/fastq/{sample}.log",
        threads: 6
        conda:
            "../envs/rnaseq_cli.yaml"
        shell:
            """
            (rm -rf {params.tmp} && mkdir -p {params.tmp}
             fasterq-dump --split-files -e {threads} -t {params.tmp} -O {params.tmp} {input}
             n=$(( $(wc -l < {params.tmp}/{params.run}_1.fastq) / 4 ))
             if [ "$n" -ne {params.pairs} ]; then echo "read pairs $n != expected {params.pairs}"; exit 1; fi
             echo "read pairs OK: $n"
             pigz -p {threads} -c {params.tmp}/{params.run}_1.fastq > {output.r1}
             pigz -p {threads} -c {params.tmp}/{params.run}_2.fastq > {output.r2}
             rm -rf {params.tmp}) > {log} 2>&1
            """


rule fastp:
    """Trim adapters and low-quality ends; write a QC report per sample."""
    input:
        r1="resources/fastq/{sample}_1.fastq.gz",
        r2="resources/fastq/{sample}_2.fastq.gz",
    output:
        r1=temp("resources/trimmed/{sample}_1.fastq.gz"),
        r2=temp("resources/trimmed/{sample}_2.fastq.gz"),
        json="results/rnaseq/fastp/{sample}.json",
        html="results/rnaseq/fastp/{sample}.html",
    log:
        "logs/fastp/{sample}.log",
    threads: 4
    conda:
        "../envs/rnaseq_cli.yaml"
    shell:
        "fastp -i {input.r1} -I {input.r2} -o {output.r1} -O {output.r2} --detect_adapter_for_pe "
        "-w {threads} -j {output.json} -h {output.html} > {log} 2>&1"


rule salmon_gentrome:
    """Transcripts followed by the genome; the genome acts as a decoy so reads
    from outside known transcripts are not forced onto a transcript."""
    input:
        cdna="resources/downloads/arabidopsis_cdna.gz",
        ncrna="resources/downloads/arabidopsis_ncrna.gz",
        cdna_ok="resources/downloads/arabidopsis_cdna.verified",
        ncrna_ok="resources/downloads/arabidopsis_ncrna.verified",
        genome="resources/downloads/arabidopsis_genome.gz",
        fai="ref/genome.fa.fai",
    output:
        gentrome=temp("resources/salmon/gentrome.fa.gz"),
        decoys="resources/salmon/decoys.txt",
    shell:
        "cat {input.cdna} {input.ncrna} {input.genome} > {output.gentrome} && cut -f1 {input.fai} > {output.decoys}"


rule salmon_index:
    input:
        gentrome="resources/salmon/gentrome.fa.gz",
        decoys="resources/salmon/decoys.txt",
    output:
        directory("resources/salmon/index"),
    log:
        "logs/salmon_index.log",
    threads: 16
    conda:
        "../envs/rnaseq_cli.yaml"
    shell:
        "salmon index -t {input.gentrome} -d {input.decoys} -k 31 -p {threads} -i {output} > {log} 2>&1"


rule salmon_quant:
    """Count reads per transcript. The library type comes from config (set after
    checking salmon's automatic detection, -l A); salmon still records the
    observed strand compatibility in lib_format_counts.json."""
    input:
        index="resources/salmon/index",
        r1="resources/trimmed/{sample}_1.fastq.gz",
        r2="resources/trimmed/{sample}_2.fastq.gz",
    output:
        quant="results/rnaseq/salmon/{sample}/quant.sf",
        lib="results/rnaseq/salmon/{sample}/lib_format_counts.json",
        meta="results/rnaseq/salmon/{sample}/aux_info/meta_info.json",
    params:
        outdir="results/rnaseq/salmon/{sample}",
        libtype=RNA.get("salmon_libtype", "A"),
    log:
        "logs/salmon/{sample}.log",
    threads: RNA["threads"]
    conda:
        "../envs/rnaseq_cli.yaml"
    shell:
        "salmon quant -i {input.index} -l {params.libtype} -1 {input.r1} -2 {input.r2} --validateMappings "
        "--gcBias --seqBias -p {threads} -o {params.outdir} > {log} 2>&1"


rule multiqc:
    input:
        expand("results/rnaseq/fastp/{s}.json", s=SAMPLE_IDS),
        expand("results/rnaseq/salmon/{s}/quant.sf", s=SAMPLE_IDS),
    output:
        "results/rnaseq/multiqc/multiqc_report.html",
    log:
        "logs/multiqc.log",
    conda:
        "../envs/rnaseq_cli.yaml"
    shell:
        "multiqc -f -o results/rnaseq/multiqc results/rnaseq/fastp results/rnaseq/salmon > {log} 2>&1"


rule tx2gene:
    """Transcript-to-gene table from the same FASTA files as the index."""
    input:
        code=CODE,
        cdna="resources/downloads/arabidopsis_cdna.gz",
        ncrna="resources/downloads/arabidopsis_ncrna.gz",
    output:
        tx2gene="results/rnaseq/tx2gene.tsv",
        genes="results/rnaseq/genes.tsv",
    shell:
        "{PY} tx2gene --fasta {input.cdna} {input.ncrna} --out-tx2gene {output.tx2gene} --out-genes {output.genes}"


rule rnaseq_qc:
    input:
        code=CODE,
        samples=RNA["samples"],
        fastp=expand("results/rnaseq/fastp/{s}.json", s=SAMPLE_IDS),
        salmon=expand("results/rnaseq/salmon/{s}/quant.sf", s=SAMPLE_IDS),
    output:
        table="results/rnaseq/qc/sample_qc.tsv",
        warnings="results/rnaseq/qc/warnings.txt",
    params:
        min_mapped=RNA["min_pct_mapped"],
    shell:
        "{PY} rnaseq-qc --samples {input.samples} --fastp-dir results/rnaseq/fastp "
        "--salmon-dir results/rnaseq/salmon --out {output.table} --out-warnings {output.warnings} "
        "--min-mapped {params.min_mapped}"


rule deseq2:
    input:
        samples=RNA["samples"],
        tx2gene="results/rnaseq/tx2gene.tsv",
        genes="results/rnaseq/genes.tsv",
        quant=expand("results/rnaseq/salmon/{s}/quant.sf", s=SAMPLE_IDS),
    output:
        dir=directory(DESEQ),
    params:
        quant_dir="results/rnaseq/salmon",
        exclude_samples=RNA.get("exclude_samples") or [],
        exclude_chromosomes=RNA.get("exclude_chromosomes") or [],
        group_levels=RNA["group_levels"],
        contrasts=RNA["contrasts"],
        alpha=RNA["alpha"],
        lfc_threshold=RNA["lfc_threshold"],
        min_count=RNA["min_count"],
        min_samples=RNA["min_samples"],
        fri_gene=RNA["fri_gene"],
        fri_window=RNA["fri_window"],
    log:
        "logs/deseq2.log",
    conda:
        "../envs/deseq2.yaml"
    script:
        "../scripts/deseq2.R"


rule positive_control:
    input:
        code=CODE,
        deseq=DESEQ,
    output:
        "results/rnaseq/qc/positive_control.txt",
    params:
        gene=RNA["control_gene"],
    shell:
        "{PY} positive-control --deseq-dir {input.deseq} --gene {params.gene} --out {output}"


rule rnaseq_figures:
    input:
        code=CODE,
        qc="results/rnaseq/qc/sample_qc.tsv",
        deseq=DESEQ,
    output:
        expand("results/figures/{fig}.{ext}",
               fig=["figure2_read_qc", "figure3_sample_similarity", "figure4_volcano",
                    "figure5_marker_genes", "figure6_top_genes_heatmap", "figureS1_ma_plots",
                    "figureS2_dispersion"],
               ext=["pdf", "svg", "png"]),
    log:
        "logs/rnaseq_figures.log",
    shell:
        "{PY} rnaseq-figures --config config/config.yaml --qc {input.qc} --deseq-dir {input.deseq} "
        "--out-dir results/figures > {log} 2>&1"

# Comparison with the bacterium, the submission text, the figure, QC and provenance.


rule compare:
    input:
        code=CODE,
        chrom="results/tables/chromosome_table.tsv",
        bact="results/tables/bacterium_stats.tsv",
        genes="results/tables/protein_coding_genes_per_chromosome.tsv",
        tx=f"results/tables/{GENE}_transcripts.tsv",
        ex=f"results/tables/{GENE}_first_transcript_exons.tsv",
    output:
        table="results/tables/gc_by_compartment.tsv",
        md="results/SUBMISSION.md",
    log:
        "logs/compare.log",
    shell:
        "{PY} compare --config config/config.yaml --chrom-table {input.chrom} --bacterium {input.bact} "
        "--genes {input.genes} --transcripts {input.tx} --exons {input.ex} "
        "--out-table {output.table} --out-md {output.md} > {log} 2>&1"


rule figure:
    input:
        code=CODE,
        chrom="results/tables/chromosome_table.tsv",
        genes="results/tables/protein_coding_genes_per_chromosome.tsv",
        bact="results/tables/bacterium_stats.tsv",
    output:
        expand("results/figures/figure1_gc_and_genes.{ext}", ext=["pdf", "svg", "png", "tiff"]),
        "results/figures/figure1_gc_and_genes_source_data.tsv",
        "results/figures/figure1_gc_and_genes_legend.md",
    log:
        "logs/figure.log",
    shell:
        "{PY} figure --config config/config.yaml --chrom-table {input.chrom} --genes {input.genes} "
        "--bacterium {input.bact} --out-prefix results/figures/figure1_gc_and_genes > {log} 2>&1"


rule crosscheck:
    input:
        code=CODE,
        chrom="results/tables/chromosome_table.tsv",
        genes="results/tables/protein_coding_genes_per_chromosome.tsv",
        fai="ref/genome.fa.fai",
        seqkit="results/qc/seqkit_fx2tab.tsv",
        awk="results/qc/awk_protein_coding_per_chrom.txt",
    output:
        "results/qc/crosscheck.txt",
    log:
        "logs/crosscheck.log",
    shell:
        "{PY} crosscheck --config config/config.yaml --chrom-table {input.chrom} --genes {input.genes} "
        "--fai {input.fai} --seqkit {input.seqkit} --awk {input.awk} --out {output} > {log} 2>&1"


rule slide_commands:
    """The exact commands from the course slide, kept for teaching and comparison."""
    input:
        fa="ref/genome.fa",
        fai="ref/genome.fa.fai",
        gff="ref/genes.gff3",
    output:
        "results/qc/slide_commands_output.txt",
    shell:
        "bash workflow/scripts/02_explore_genome.sh {input.fa} {input.gff} > {output} 2>&1"


rule run_info:
    """Provenance: what was run, when, with which data and tool versions."""
    input:
        expand("resources/downloads/{name}.verified", name=DOWNLOADS),
        "results/qc/crosscheck.txt",
    output:
        "results/run_info.txt",
    params:
        release=config["ensembl_release"],
    shell:
        r"""
        {{
          echo "date_utc:        $(date -u +%Y-%m-%dT%H:%M:%SZ)"
          echo "host:            $(uname -srm)"
          # Commit of the code; "-dirty" if code or settings differ from it (results/ is ignored: the run rewrites it).
          if c=$(git rev-parse --short HEAD 2>/dev/null); then
            git diff --quiet HEAD -- . ':(exclude)results' ':(exclude)logs' || c="$c-dirty"
          else c="not a git repository"; fi
          echo "git_commit:      $c"
          echo "ensembl_release: {params.release}"
          echo
          echo "## downloads (verified)"
          cat {input[0]} {input[1]} {input[2]}
          echo
          echo "## tools"
          echo "snakemake  $(snakemake --version)"
          samtools --version | head -1
          seqkit version
          python --version
          python -c "import pandas, matplotlib; print('pandas', pandas.__version__); print('matplotlib', matplotlib.__version__)"
        }} > {output}
        """

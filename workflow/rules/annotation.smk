# Task steps 4 and 5: protein-coding genes per chromosome; exons of FLC's first transcript.


rule gene_counts:
    input:
        code=CODE,
        gff3="ref/genes.gff3",
    output:
        "results/tables/protein_coding_genes_per_chromosome.tsv",
    log:
        "logs/gene_counts.log",
    shell:
        "{PY} gene-counts --gff3 {input.gff3} --config config/config.yaml --out {output} > {log} 2>&1"


rule awk_gene_counts:
    """Corrected one-liner (matches biotype in column 9 only), used for cross-checking."""
    input:
        "ref/genes.gff3",
    output:
        "results/qc/awk_protein_coding_per_chrom.txt",
    shell:
        r"""awk -F'\t' '$3=="gene" && $9 ~ /(^|;)biotype=protein_coding(;|$)/ {{print $1}}' {input} \
            | sort | uniq -c > {output}"""


rule gene_transcripts:
    input:
        code=CODE,
        gff3="ref/genes.gff3",
    output:
        transcripts=f"results/tables/{GENE}_transcripts.tsv",
        exons=f"results/tables/{GENE}_first_transcript_exons.tsv",
    params:
        gene=GENE,
    log:
        f"logs/{GENE}_transcripts.log",
    shell:
        "{PY} transcript --gff3 {input.gff3} --gene {params.gene} "
        "--out-transcripts {output.transcripts} --out-exons {output.exons} > {log} 2>&1"

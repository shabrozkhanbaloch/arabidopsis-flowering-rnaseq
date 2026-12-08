# Task step 3: chromosome / length / GC% table (Mt and Pt included).


rule faidx:
    """samtools index: gives the official length of every sequence."""
    input:
        "ref/{genome}.fa",
    output:
        "ref/{genome}.fa.fai",
    shell:
        "samtools faidx {input}"


rule chromosome_table:
    input:
        code=CODE,
        fasta="ref/genome.fa",
    output:
        "results/tables/chromosome_table.tsv",
    params:
        comp=json.dumps(AT["compartments"]),
    log:
        "logs/chromosome_table.log",
    shell:
        "{PY} fasta-stats --fasta {input.fasta} --compartments '{params.comp}' --out {output} > {log} 2>&1"


rule bacterium_stats:
    input:
        code=CODE,
        fasta="ref/bacterium.fa",
    output:
        "results/tables/bacterium_stats.tsv",
    log:
        "logs/bacterium_stats.log",
    shell:
        "{PY} fasta-stats --fasta {input.fasta} --default-compartment bacterium --out {output} > {log} 2>&1"


rule seqkit_gc:
    """Independent GC% from seqkit, used only for cross-checking."""
    input:
        "ref/genome.fa",
    output:
        "results/qc/seqkit_fx2tab.tsv",
    shell:
        "seqkit fx2tab -n -i -l -g -H {input} > {output}"

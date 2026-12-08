# Stage 3: check each plant's genotype from its own RNA-seq reads.
#
#   reads -> minimap2 (genome, splice-aware) -> keep chromosome 4 -> bcftools (all samples together)
#   -> FRI allele per sample (is it really Col or Col-FRI?) and the extent of the
#      chromosome segment that Col-FRI carries from another strain (introgression)
#
# No sample labels are used to call genotypes, so the check can catch mislabelled samples.

GENO = "results/rnaseq/genotype"
GT = RNA["genotype"]


rule minimap2_index:
    input:
        "ref/genome.fa",
    output:
        "resources/minimap2/genome.splice_sr.mmi",
    log:
        "logs/minimap2_index.log",
    threads: 8
    conda:
        "../envs/genotype.yaml"
    shell:
        "minimap2 -x splice:sr -t {threads} -d {output} {input} > {log} 2>&1"


rule chrom_align:
    """Align one sample and keep uniquely placed reads (MAPQ >= 20) on the scanned chromosome."""
    input:
        index="resources/minimap2/genome.splice_sr.mmi",
        r1="resources/fastq/{sample}_1.fastq.gz",
        r2="resources/fastq/{sample}_2.fastq.gz",
    output:
        bam=f"{GENO}/bam/{{sample}}.bam",
        bai=f"{GENO}/bam/{{sample}}.bam.bai",
    params:
        chrom=GT["chromosome"],
        tmp=f"{GENO}/bam/{{sample}}.tmp",
    log:
        "logs/genotype/{sample}.align.log",
    threads: 8
    conda:
        "../envs/genotype.yaml"
    shell:
        """
        (minimap2 -ax splice:sr -t {threads} -R '@RG\\tID:{wildcards.sample}\\tSM:{wildcards.sample}' \
            {input.index} {input.r1} {input.r2} \
         | samtools view -u -q 20 -e 'rname=="{params.chrom}"' - \
         | samtools sort -@ 2 -T {params.tmp} -o {output.bam} -
         samtools index {output.bam}) > {log} 2>&1
        """


rule call_variants:
    """Call SNPs and indels on the scanned chromosome across all samples at once."""
    input:
        ref="ref/genome.fa",
        fai="ref/genome.fa.fai",
        bams=expand(f"{GENO}/bam/{{s}}.bam", s=SAMPLE_IDS),
    output:
        f"{GENO}/variants.tsv.gz",
    params:
        chrom=GT["chromosome"],
    log:
        "logs/genotype/call_variants.log",
    threads: 4
    conda:
        "../envs/genotype.yaml"
    shell:
        # mpileup: base and mapping quality >= 20, per-sample allele depths (AD).
        # Output: one row per variant with the allele depths of every sample, in sample order.
        """
        (bcftools mpileup -f {input.ref} -r {params.chrom} -q 20 -Q 20 -d 2000 -a AD,DP {input.bams} -Ou \
         | bcftools call -mv -Ou \
         | bcftools view -i 'QUAL>=30' -m2 -M2 -Ou \
         | bcftools query -H -f '%POS\\t%REF\\t%ALT\\t%QUAL[\\t%AD]\\n' \
         | gzip > {output}) 2> {log}
        """


rule genotype_report:
    """FRI allele per sample and the introgressed segment, from the variant table."""
    input:
        code=CODE,
        variants=f"{GENO}/variants.tsv.gz",
        genes="results/rnaseq/genes.tsv",
        samples=RNA["samples"],
    output:
        calls=f"{GENO}/fri_genotype.tsv",
        sites=f"{GENO}/marker_sites.tsv",
        segment=f"{GENO}/introgression.bed",
        report=f"{GENO}/genotype_report.txt",
    params:
        gene=RNA["fri_gene"],
        chrom=GT["chromosome"],
    shell:
        "{PY} genotype --variants {input.variants} --genes {input.genes} --samples {input.samples} "
        "--gene {params.gene} --chrom {params.chrom} --out-calls {output.calls} --out-sites {output.sites} "
        "--out-segment {output.segment} --out-report {output.report}"


rule flc_dependent:
    """Genes that FRI changes and vernalisation changes back (pattern expected of FLC targets)."""
    input:
        code=CODE,
        deseq=DESEQ,
        segment=f"{GENO}/introgression.bed",
    output:
        "results/rnaseq/flc_dependent_genes.tsv",
    shell:
        "{PY} flc-dependent --config config/config.yaml --deseq-dir {input.deseq} --segment {input.segment} "
        "--out {output}"


rule story_figures:
    input:
        code=CODE,
        deseq=DESEQ,
        flc_dep="results/rnaseq/flc_dependent_genes.tsv",
        calls=f"{GENO}/fri_genotype.tsv",
        sites=f"{GENO}/marker_sites.tsv",
        segment=f"{GENO}/introgression.bed",
    output:
        expand("results/figures/{fig}.{ext}",
               fig=["figure7_flowering_pathway", "figure8_fri_vs_cold", "figure9_flc_vs_targets",
                    "figureS3_genotype"],
               ext=["pdf", "svg", "png"]),
    log:
        "logs/story_figures.log",
    shell:
        "{PY} story-figures --config config/config.yaml --deseq-dir {input.deseq} --flc-dependent {input.flc_dep} "
        "--genotype-dir {GENO} --out-dir results/figures > {log} 2>&1"

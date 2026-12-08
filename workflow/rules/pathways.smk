# Stage 3, pathways (A6): which biological processes shift as a whole in each comparison?
#
#   DESeq2 model -> every gene ranked by its test statistic -> GSEA on GO biological processes
#   -> tables per comparison, plain-text report, Supplementary Figure S6

PATHWAYS = "results/rnaseq/pathways"


rule gsea:
    """Ranked gene-set test (fgsea) on GO biological processes, per comparison."""
    input:
        deseq=DESEQ,     # directory output of rule deseq2; the script reads dds.rds from it
    output:
        dir=directory(PATHWAYS),
    params:
        contrasts=RNA["contrasts"],
        alpha=RNA["alpha"],
        min_size=RNA["pathways"]["min_size"],
        max_size=RNA["pathways"]["max_size"],
    log:
        "logs/gsea.log",
    conda:
        "../envs/gsea.yaml"
    script:
        "../scripts/gsea.R"


rule pathway_report:
    """Plain-text summary of the pathway results and Supplementary Figure S6."""
    input:
        code=CODE,
        pathways=PATHWAYS,
        genes="results/rnaseq/genes.tsv",    # gene symbols for the report
    params:
        # Config values the script reads; listed so that changing them reruns this step.
        alpha=RNA["alpha"],
        story=RNA["story"],
        contrasts=RNA["contrasts"],
    output:
        "results/rnaseq/pathways_report.txt",
        expand("results/figures/figureS6_pathways.{ext}", ext=["pdf", "svg", "png"]),
    log:
        "logs/pathway_report.log",
    shell:
        "{PY} pathways --config config/config.yaml --pathways-dir {input.pathways} "
        "--out {output[0]} --fig-dir results/figures > {log} 2>&1"

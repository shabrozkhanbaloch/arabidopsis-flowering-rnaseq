# Stage 3, robustness: are the results stable, and what is the main variation between plants?
#
#   DESeq2 fit -> refit with 1..k hidden factors (sensitivity.R) -> how many calls change?
#   expression -> gene-set scores per plant -> what PC1 and PC2 follow (Figures S4, S5)

SENS = "results/rnaseq/sensitivity"


rule sensitivity:
    """Refit DESeq2 with hidden factors estimated from the residuals; compare with the main model."""
    input:
        deseq=DESEQ,     # directory output of rule deseq2; the script reads dds.rds from it
    output:
        dir=directory(SENS),
    params:
        max_factors=RNA["sensitivity"]["max_factors"],
        contrasts=RNA["contrasts"],
        alpha=RNA["alpha"],
        lfc_threshold=RNA["lfc_threshold"],
        key_genes=list(RNA["pathway_genes"]),
    log:
        "logs/sensitivity.log",
    conda:
        "../envs/deseq2.yaml"
    script:
        "../scripts/sensitivity.R"


rule variation:
    """Gene-set scores per plant against PC1/PC2 and the hidden factors; Figures S4 and S5."""
    input:
        code=CODE,
        deseq=DESEQ,
        sens=SENS,
        genes="results/rnaseq/genes.tsv",    # gene symbols for the report
    params:
        # Config values the script reads; listed so that changing them reruns this step.
        alpha=RNA["alpha"],
        signatures=RNA["signatures"],
        pathway_genes=RNA["pathway_genes"],
        story=RNA["story"],
        contrasts=RNA["contrasts"],
    output:
        "results/rnaseq/variation/report.txt",
        "results/rnaseq/variation/signature_scores.tsv",
        "results/rnaseq/variation/correlations.tsv",
        "results/rnaseq/variation/pc_drivers.tsv",
        expand("results/figures/{fig}.{ext}", fig=["figureS4_main_variation", "figureS5_sensitivity"],
               ext=["pdf", "svg", "png"]),
    log:
        "logs/variation.log",
    shell:
        "{PY} variation --config config/config.yaml --deseq-dir {input.deseq} --sensitivity-dir {input.sens} "
        "--out-dir results/rnaseq/variation --fig-dir results/figures > {log} 2>&1"

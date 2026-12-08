"""Command-line entry point: ``python -m arabi <command> ...``.

Each sub-command is a thin wrapper around one module, so Snakemake rules stay
one line long and every piece can also be run by hand.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


def _yaml(path):
    import yaml

    with open(path) as fh:
        return yaml.safe_load(fh)


def cmd_verify(a):
    from arabi import checksums

    fn = checksums.verify_ensembl if a.kind == "ensembl" else checksums.verify_ncbi
    line = fn(a.file, a.checksums, a.remote_name)
    Path(a.out).write_text(line + "\n")
    print(line)


def cmd_fasta_stats(a):
    from arabi.fasta_stats import stats_table

    comp = json.loads(a.compartments) if a.compartments else None
    df = stats_table(a.fasta, comp, default=a.default_compartment)
    df.to_csv(a.out, sep="\t", index=False)
    print(df.to_string(index=False))


def cmd_gene_counts(a):
    from arabi.gene_counts import counts_table

    cfg = _yaml(a.config)["arabidopsis"]
    df = counts_table(a.gff3, cfg["expected_sequences"], cfg["compartments"])
    df.to_csv(a.out, sep="\t", index=False)
    print(df.to_string(index=False))


def cmd_transcript(a):
    from arabi.transcript import exons_table, gene_transcripts, transcripts_table

    txs = gene_transcripts(a.gff3, a.gene)
    transcripts_table(txs).to_csv(a.out_transcripts, sep="\t", index=False)
    exons_table(txs[0]).to_csv(a.out_exons, sep="\t", index=False)
    print(f"{a.gene}: first transcript {txs[0].id} has {len(txs[0].exons)} exons")


def cmd_compare(a):
    import pandas as pd

    from arabi.compare import compartment_table, submission_markdown

    cfg = _yaml(a.config)
    plant = pd.read_csv(a.chrom_table, sep="\t", dtype={"sequence": str})
    bact = pd.read_csv(a.bacterium, sep="\t", dtype={"sequence": str})
    comp = compartment_table(plant, bact, cfg["bacterium"]["name"])
    comp.to_csv(a.out_table, sep="\t", index=False)
    genes = pd.read_csv(a.genes, sep="\t", dtype={"sequence": str})
    tx = pd.read_csv(a.transcripts, sep="\t")
    ex = pd.read_csv(a.exons, sep="\t")
    Path(a.out_md).write_text(submission_markdown(plant, comp, genes, tx, ex, cfg["bacterium"]["name"],
                                                  cfg["bacterium"]["short"], cfg["ensembl_release"]))
    print(comp.to_string(index=False))


def cmd_figure(a):
    import pandas as pd

    from arabi.figure import make_figure

    cfg = _yaml(a.config)
    plant = pd.read_csv(a.chrom_table, sep="\t", dtype={"sequence": str})
    genes = pd.read_csv(a.genes, sep="\t", dtype={"sequence": str})
    bact = pd.read_csv(a.bacterium, sep="\t", dtype={"sequence": str})
    family = make_figure(plant, genes, bact, cfg["bacterium"]["short"], a.out_prefix,
                         bacterium_name=cfg["bacterium"]["name"])
    print(f"figure written with font: {family}")


def cmd_crosscheck(a):
    import pandas as pd

    from arabi import crosscheck as cc

    cfg = _yaml(a.config)
    plant = pd.read_csv(a.chrom_table, sep="\t", dtype={"sequence": str})
    genes = pd.read_csv(a.genes, sep="\t", dtype={"sequence": str})
    report = cc.run(plant, genes, cc.read_fai(a.fai), cc.read_seqkit(a.seqkit), cc.read_awk_counts(a.awk),
                    cfg["arabidopsis"]["expected_sequences"], cfg["gc_tolerance"])
    Path(a.out).write_text("\n".join(report) + "\nALL CHECKS PASSED\n")
    print("\n".join(report))


# ---- Stage 2: RNA-seq ----------------------------------------------------------

def cmd_samplesheet(a):
    from arabi import ena

    rows = ena.fetch_sample_sheet(a.project)
    ena.write_sheet(rows, a.out)
    print(f"{len(rows)} samples written to {a.out}")


def cmd_tx2gene(a):
    from arabi.rnaseq import gene_table, tx2gene

    tx = tx2gene(a.fasta)
    tx[["transcript_id", "gene_id"]].to_csv(a.out_tx2gene, sep="\t", index=False)
    gene_table(tx).to_csv(a.out_genes, sep="\t", index=False)
    print(f"{len(tx):,} transcripts from {tx['gene_id'].nunique():,} genes")


def cmd_rnaseq_qc(a):
    import pandas as pd

    from arabi.rnaseq import qc_warnings, sample_qc

    samples = pd.read_csv(a.samples, sep="\t", comment="#")
    rows = [sample_qc(s, Path(a.fastp_dir) / f"{s}.json", Path(a.salmon_dir) / s) for s in samples["sample"]]
    qc = samples[["sample", "group", "block", "date"]].merge(pd.DataFrame(rows), on="sample")
    qc.to_csv(a.out, sep="\t", index=False)
    warnings = qc_warnings(qc, a.min_mapped)
    Path(a.out_warnings).write_text("\n".join(warnings) + "\n" if warnings else "no warnings\n")
    print(qc.to_string(index=False))


def cmd_positive_control(a):
    import pandas as pd

    from arabi.rnaseq import genotype_flags, positive_control

    norm = pd.read_csv(Path(a.deseq_dir) / "normalized_counts.tsv", sep="\t", index_col=0)
    coldata = pd.read_csv(Path(a.deseq_dir) / "coldata.tsv", sep="\t")
    passed, text = positive_control(norm, coldata, a.gene)
    flags = genotype_flags(norm, coldata, a.gene)
    text += "\n" + ("\n".join(flags) if flags else "No sample has an FLC level typical of the other genotype")
    Path(a.out).write_text(text + f"\n{'POSITIVE CONTROL PASSED' if passed else 'POSITIVE CONTROL FAILED'}\n")
    print(text)  # reported either way; a failure is information, not a crash


def cmd_rnaseq_figures(a):
    from arabi import rnaseq_figures

    rnaseq_figures.make_all(_yaml(a.config), a.qc, a.deseq_dir, a.out_dir)


def cmd_figures_readme(a):
    from arabi import figure_docs

    figure_docs.write_readme(_yaml(a.config), a.figures_dir, a.results_dir, a.out)


def cmd_genotype(a):
    """FRI allele per sample and the introgressed segment (see arabi.genotype)."""
    import pandas as pd

    from arabi import genotype as gt

    sites, ref, alt = gt.read_variants(a.variants)
    genes = pd.read_csv(a.genes, sep="\t", index_col=0)
    samples = pd.read_csv(a.samples, sep="\t", comment="#")
    fri = genes.loc[a.gene]
    calls, fri_sites = gt.call_fri(sites, ref, alt, int(fri.start), int(fri.end))
    markers = gt.marker_sites(sites, ref, alt, calls)
    segment = gt.trace_segment(markers, int((fri.start + fri.end) // 2))
    labels = dict(zip(samples["sample"], samples["genotype"]))
    calls.insert(1, "label", calls["sample"].map(labels))
    calls.to_csv(a.out_calls, sep="\t", index=False)
    markers.to_csv(a.out_sites, sep="\t", index=False)
    # BED is 0-based, half-open; empty file when no segment could be traced.
    Path(a.out_segment).write_text(f"{a.chrom}\t{segment[0] - 1}\t{segment[1]}\n" if segment else "")
    text = gt.report(calls, labels, fri_sites, segment, markers, a.gene, a.chrom)
    Path(a.out_report).write_text(text + "\n")
    print(text)


def cmd_flc_dependent(a):
    """Genes that FRI changes and vernalisation changes back (see arabi.rnaseq.flc_dependent)."""
    from arabi.rnaseq import flc_dependent

    cfg = _yaml(a.config)["rnaseq"]
    flc_dependent(a.deseq_dir, cfg, a.segment).to_csv(a.out, sep="\t", index=False)


def cmd_story_figures(a):
    from arabi import story_figures

    story_figures.make_all(_yaml(a.config), a.deseq_dir, a.flc_dependent, a.genotype_dir, a.out_dir)


def cmd_variation(a):
    """Main axes of variation explained (A7) and the sensitivity summary (A4); Figures S4-S5."""
    from arabi import variation

    variation.make_all(_yaml(a.config), a.deseq_dir, a.sensitivity_dir, a.out_dir, a.fig_dir)


def cmd_pathways(a):
    """Ranked pathway analysis report and Supplementary Figure S6 (A6)."""
    from arabi import pathways

    pathways.make_all(_yaml(a.config), a.pathways_dir, a.out, a.fig_dir)


def cmd_diagram(a):
    from arabi.diagram import render

    render(sys.stdin.read(), a.out)
    print(f"workflow diagram written to {a.out}.svg and {a.out}.png")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="arabi", description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)

    s = sub.add_parser("verify", help="verify a download against published checksums")
    s.add_argument("--kind", choices=["ensembl", "ncbi"], required=True)
    s.add_argument("--file", required=True)
    s.add_argument("--checksums", required=True)
    s.add_argument("--remote-name", required=True)
    s.add_argument("--out", required=True)
    s.set_defaults(func=cmd_verify)

    s = sub.add_parser("fasta-stats", help="length / GC%% / N per sequence")
    s.add_argument("--fasta", required=True)
    s.add_argument("--compartments", help="JSON mapping sequence -> compartment")
    s.add_argument("--default-compartment", default="unknown")
    s.add_argument("--out", required=True)
    s.set_defaults(func=cmd_fasta_stats)

    s = sub.add_parser("gene-counts", help="protein-coding genes per chromosome")
    s.add_argument("--gff3", required=True)
    s.add_argument("--config", required=True)
    s.add_argument("--out", required=True)
    s.set_defaults(func=cmd_gene_counts)

    s = sub.add_parser("transcript", help="exons of a gene's first transcript")
    s.add_argument("--gff3", required=True)
    s.add_argument("--gene", required=True)
    s.add_argument("--out-transcripts", required=True)
    s.add_argument("--out-exons", required=True)
    s.set_defaults(func=cmd_transcript)

    s = sub.add_parser("compare", help="compartment GC%% vs bacterium + submission")
    for opt in ("config", "chrom-table", "bacterium", "genes", "transcripts", "exons", "out-table", "out-md"):
        s.add_argument(f"--{opt}", required=True)
    s.set_defaults(func=cmd_compare)

    s = sub.add_parser("figure", help="publication-ready figure")
    for opt in ("config", "chrom-table", "genes", "bacterium", "out-prefix"):
        s.add_argument(f"--{opt}", required=True)
    s.set_defaults(func=cmd_figure)

    s = sub.add_parser("crosscheck", help="compare against samtools/seqkit/awk")
    for opt in ("config", "chrom-table", "genes", "fai", "seqkit", "awk", "out"):
        s.add_argument(f"--{opt}", required=True)
    s.set_defaults(func=cmd_crosscheck)

    s = sub.add_parser("samplesheet", help="build config/samples.tsv from ENA")
    s.add_argument("--project", required=True)
    s.add_argument("--out", required=True)
    s.set_defaults(func=cmd_samplesheet)

    s = sub.add_parser("tx2gene", help="transcript-to-gene table from Ensembl FASTA headers")
    s.add_argument("--fasta", nargs="+", required=True)
    s.add_argument("--out-tx2gene", required=True)
    s.add_argument("--out-genes", required=True)
    s.set_defaults(func=cmd_tx2gene)

    s = sub.add_parser("rnaseq-qc", help="per-sample QC table from fastp + salmon")
    for opt in ("samples", "fastp-dir", "salmon-dir", "out", "out-warnings"):
        s.add_argument(f"--{opt}", required=True)
    s.add_argument("--min-mapped", type=float, default=80.0)
    s.set_defaults(func=cmd_rnaseq_qc)

    s = sub.add_parser("positive-control", help="FLC direction check")
    for opt in ("deseq-dir", "gene", "out"):
        s.add_argument(f"--{opt}", required=True)
    s.set_defaults(func=cmd_positive_control)

    s = sub.add_parser("rnaseq-figures", help="Figures 2-6 and supplementary figures")
    for opt in ("config", "qc", "deseq-dir", "out-dir"):
        s.add_argument(f"--{opt}", required=True)
    s.set_defaults(func=cmd_rnaseq_figures)

    s = sub.add_parser("figures-readme", help="plain-language README for all figures")
    for opt in ("config", "figures-dir", "results-dir", "out"):
        s.add_argument(f"--{opt}", required=True)
    s.set_defaults(func=cmd_figures_readme)

    s = sub.add_parser("genotype", help="FRI allele per sample and introgressed segment from variant calls")
    for opt in ("variants", "genes", "samples", "gene", "chrom", "out-calls", "out-sites", "out-segment",
                "out-report"):
        s.add_argument(f"--{opt}", required=True)
    s.set_defaults(func=cmd_genotype)

    s = sub.add_parser("flc-dependent", help="genes changed by FRI and reversed by vernalisation")
    for opt in ("config", "deseq-dir", "segment", "out"):
        s.add_argument(f"--{opt}", required=True)
    s.set_defaults(func=cmd_flc_dependent)

    s = sub.add_parser("story-figures", help="Figures 7-9 and Supplementary Figure S3")
    for opt in ("config", "deseq-dir", "flc-dependent", "genotype-dir", "out-dir"):
        s.add_argument(f"--{opt}", required=True)
    s.set_defaults(func=cmd_story_figures)

    s = sub.add_parser("variation", help="what drives PC1/PC2, sensitivity summary, Figures S4-S5")
    for opt in ("config", "deseq-dir", "sensitivity-dir", "out-dir", "fig-dir"):
        s.add_argument(f"--{opt}", required=True)
    s.set_defaults(func=cmd_variation)

    s = sub.add_parser("pathways", help="pathway (GSEA) report and Figure S6")
    for opt in ("config", "pathways-dir", "out", "fig-dir"):
        s.add_argument(f"--{opt}", required=True)
    s.set_defaults(func=cmd_pathways)

    s = sub.add_parser("diagram", help="styled workflow diagram from `snakemake --rulegraph` (stdin)")
    s.add_argument("--out", required=True, help="output prefix, e.g. docs/workflow")
    s.set_defaults(func=cmd_diagram)
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    args.func(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())

"""RNA-seq helpers: transcript-to-gene table, per-sample QC, FLC positive control.

The heavy lifting is done by standard tools (fastp, salmon, DESeq2); this
module only reads their outputs and turns them into tidy tables.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np

from arabi.seqio import open_text

# Ensembl FASTA header: ">AT5G10140.1 cdna chromosome:TAIR10:5:3173382:3179448:-1 gene:AT5G10140 ..."
_LOC = re.compile(r"chromosome:[^:]+:([^:]+):(\d+):(\d+):(-?1)")


def parse_header(header: str) -> dict:
    """Split one Ensembl cDNA/ncRNA FASTA header into fields."""
    parts = header.lstrip(">").split()
    fields = dict(p.split(":", 1) for p in parts[2:] if ":" in p and not p.startswith("chromosome:"))
    loc = _LOC.search(header)
    return {
        "transcript_id": parts[0],
        "gene_id": fields.get("gene", parts[0].rsplit(".", 1)[0]),
        "gene_symbol": fields.get("gene_symbol", fields.get("gene", "")),
        "gene_biotype": fields.get("gene_biotype", ""),
        "chromosome": loc.group(1) if loc else "",
        "start": int(loc.group(2)) if loc else -1,
        "end": int(loc.group(3)) if loc else -1,
    }


def tx2gene(fasta_paths: list[str | Path]):
    """Transcript -> gene table built from the same FASTA files as the salmon
    index, so the IDs match exactly (cDNA and ncRNA both covered)."""
    import pandas as pd

    rows = []
    for path in fasta_paths:
        with open_text(path) as fh:
            rows += [parse_header(line.strip()) for line in fh if line.startswith(">")]
    df = pd.DataFrame(rows).drop_duplicates("transcript_id")
    return df


def gene_table(tx):
    """One row per gene: symbol, biotype and position (span of its transcripts)."""
    return (tx.groupby("gene_id")
              .agg(gene_symbol=("gene_symbol", "first"), gene_biotype=("gene_biotype", "first"),
                   chromosome=("chromosome", "first"), start=("start", "min"), end=("end", "max"))
              .reset_index())


def sample_qc(sample: str, fastp_json: str | Path, salmon_dir: str | Path) -> dict:
    """Collect read counts, mapping rate and library type for one sample."""
    fp = json.loads(Path(fastp_json).read_text())["summary"]
    salmon_dir = Path(salmon_dir)
    meta = json.loads((salmon_dir / "aux_info" / "meta_info.json").read_text())
    lib = json.loads((salmon_dir / "lib_format_counts.json").read_text())
    processed = meta["num_processed"]
    return {
        "sample": sample,
        "read_pairs_raw": fp["before_filtering"]["total_reads"] // 2,   # fastp counts both mates
        "read_pairs_trimmed": fp["after_filtering"]["total_reads"] // 2,
        "pct_q30": round(100 * fp["after_filtering"]["q30_rate"], 2),
        "pct_mapped": round(meta["percent_mapped"], 2),
        "pct_decoy": round(100 * meta.get("num_decoy_fragments", 0) / processed, 2) if processed else 0.0,
        "library_type": lib["expected_format"],
        "strand_compatible_ratio": round(lib["compatible_fragment_ratio"], 4),
    }


def qc_warnings(qc, min_mapped: float) -> list[str]:
    """Plain-language warnings for samples that look off."""
    out = []
    for r in qc.itertuples():
        if r.pct_mapped < min_mapped:
            out.append(f"{r.sample}: only {r.pct_mapped:.1f}% of reads mapped (threshold {min_mapped}%)")
        if r.strand_compatible_ratio < 0.9:
            out.append(f"{r.sample}: only {100 * r.strand_compatible_ratio:.0f}% of fragments fit the library type")
    types = sorted(set(qc["library_type"]))
    if len(types) > 1:
        out.append(f"samples disagree on library type: {types}")
    return out


def positive_control(norm, coldata, gene_id: str) -> tuple[bool, str]:
    """FLC check: higher in FRI_NV than Col_NV, and lower in FRI_V than FRI_NV.

    ``norm``: genes x samples normalised counts; ``coldata``: has ``sample`` and ``group``.
    Returns (passed, report text). Uses group medians of normalised counts.
    """
    if gene_id not in norm.index:
        return False, f"{gene_id} is below the expression filter, so the check could not be made"
    med = {g: float(norm.loc[gene_id, s].median())
           for g, s in coldata.groupby("group")["sample"].apply(list).items()}
    up = med["FRI_NV"] > med["Col_NV"]
    down = med["FRI_V"] < med["FRI_NV"]
    lines = [f"{gene_id} median normalised counts: " + ", ".join(f"{g} {v:,.0f}" for g, v in med.items()),
             f"{'PASS' if up else 'FAIL'}  FRI raises FLC (FRI_NV > Col_NV)",
             f"{'PASS' if down else 'FAIL'}  vernalisation lowers FLC (FRI_V < FRI_NV)"]
    return up and down, "\n".join(lines)


def genotype_flags(norm, coldata, gene_id: str) -> list[str]:
    """Flag non-vernalised samples whose FLC level matches the other genotype.

    FLC separates Col (FRI off, FLC low) from Col-FRI (FLC high) by about
    40-fold, so a sample sitting on the wrong side of the midpoint between the
    two group medians (log2 scale) is probably mislabelled. Only a flag; the
    decision to exclude stays with the user (``exclude_samples`` in config).
    """
    import numpy as np

    if gene_id not in norm.index:
        return []
    nv = coldata[coldata["group"].isin(["Col_NV", "FRI_NV"])]
    lv = np.log2(norm.loc[gene_id, nv["sample"]].astype(float) + 1)
    med = lv.groupby(nv.set_index("sample")["group"]).median()
    mid = (med["Col_NV"] + med["FRI_NV"]) / 2
    out = []
    for s, g in nv[["sample", "group"]].itertuples(index=False):
        if (g == "Col_NV" and lv[s] > mid) or (g == "FRI_NV" and lv[s] < mid):
            other = "Col-FRI" if g == "Col_NV" else "Col"
            out.append(f"CHECK  {s}: {gene_id} level ({2 ** lv[s] - 1:,.0f}) looks like {other}, "
                       f"not its own group; possibly mislabelled")
    return out


def in_segment(genes, segment_bed: str | Path):
    """True for genes overlapping the introgressed segment in ``segment_bed``.

    Falls back to the fixed ``near_FRI`` window flag when the BED file is empty
    (segment could not be traced).
    """
    text = Path(segment_bed).read_text().split()
    if not text:
        return genes["near_FRI"].astype(bool)
    chrom, start, end = text[0], int(text[1]), int(text[2])
    return (genes["chromosome"].astype(str) == chrom) & (genes["end"] > start) & (genes["start"] <= end)


def flc_dependent(deseq_dir: str | Path, cfg: dict, segment_bed: str | Path):
    """Genes that FRI changes and vernalisation changes back: the pattern expected of FLC targets.

    Uses the plain test (any change, ``padj_any_change``) because regulators often change
    less than 2-fold. A gene is *reversed* when it changes significantly with FRI and with
    vernalisation, in opposite directions. *reset* means vernalised Col-FRI no longer
    differs from Col. Genes in the introgressed segment are kept but flagged, because they
    may differ for reasons unrelated to FRI or FLC; transcripts overlapping the FLC gene
    itself are classed "FLC locus".
    """
    import pandas as pd

    story, alpha = cfg["story"], cfg["alpha"]
    tabs = {k: pd.read_csv(Path(deseq_dir) / f"{story[k]}.tsv", sep="\t") for k in ("fri", "cold", "reset")}
    base = tabs["fri"][["gene_id", "gene_symbol", "chromosome", "start", "end", "near_FRI", "baseMean"]]
    for k, df in tabs.items():
        base = base.merge(df[["gene_id", "log2FC", "log2FC_shrunk", "padj_any_change"]]
                          .rename(columns=lambda c: c if c == "gene_id" else f"{c}_{k}"), on="gene_id", how="left")
    p = {k: base[f"padj_any_change_{k}"].fillna(1.0) for k in tabs}
    base["in_segment"] = in_segment(base, segment_bed).to_numpy()
    rev = (p["fri"] < alpha) & (p["cold"] < alpha) & (np.sign(base["log2FC_fri"]) != np.sign(base["log2FC_cold"]))
    base["reversed"] = rev
    base["pattern"] = np.where(~rev, "", np.where(base["log2FC_fri"] > 0, "follows FLC", "opposite to FLC"))
    base["reset"] = rev & (p["reset"] >= alpha)
    # Other annotated transcripts lying on the FLC gene itself (e.g. antisense lncRNAs) share reads with
    # FLC when reads are unstranded, so they are not independent evidence and get their own class.
    ctl = base.loc[base["gene_id"] == cfg["control_gene"]]
    on_flc = np.zeros(len(base), dtype=bool)
    if len(ctl):
        c = ctl.iloc[0]
        on_flc = ((base["gene_id"] != c.gene_id) & (base["chromosome"].astype(str) == str(c.chromosome))
                  & (base["end"] >= c.start) & (base["start"] <= c.end)).to_numpy()
    base["class"] = np.where(rev & on_flc, "FLC locus",
                             np.where(rev & ~base["in_segment"], "FLC-dependent", np.where(rev, "segment", "")))
    order = base["class"].map({"FLC-dependent": 0, "FLC locus": 1, "segment": 2, "": 3})
    return base.assign(_o=order, _p=p["fri"]).sort_values(["_o", "_p"]).drop(columns=["_o", "_p"])

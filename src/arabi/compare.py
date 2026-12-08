"""Pool per-sequence counts into compartments, compare with a bacterium, and
write the submission (one table + three sentences)."""

from __future__ import annotations

ORDER = ["nuclear", "chloroplast", "mitochondrion", "bacterium"]


def compartment_table(plant, bacterium, bacterium_label: str):
    """Pooled GC% per compartment: sum(G+C) / sum(A+C+G+T), not a mean of means."""
    import pandas as pd

    bact = bacterium.copy()
    bact["compartment"] = "bacterium"
    both = pd.concat([plant, bact], ignore_index=True)
    grouped = (both.groupby("compartment", sort=False)
               .agg(n_sequences=("sequence", "count"), length_bp=("length_bp", "sum"),
                    gc_bases=("gc_bases", "sum"), acgt=("acgt", "sum"))
               .reset_index())
    grouped["gc_pct"] = (100 * grouped["gc_bases"] / grouped["acgt"]).round(2)
    grouped["organism"] = grouped["compartment"].map(
        lambda c: bacterium_label if c == "bacterium" else "Arabidopsis thaliana")
    grouped["compartment"] = pd.Categorical(grouped["compartment"], ORDER, ordered=True)
    grouped = grouped.sort_values("compartment").reset_index(drop=True)
    grouped["compartment"] = grouped["compartment"].astype(str)
    return grouped[["organism", "compartment", "n_sequences", "length_bp", "gc_pct"]]


def _size(bp: int) -> str:
    return f"{bp / 1e6:.1f} Mb" if bp >= 1e6 else f"{bp / 1e3:.0f} kb"


# Differences smaller than this (percentage points) are described as "about the same".
NEAR = 1.0


def _vs(a: float, b: float) -> str:
    """Describe value ``a`` relative to ``b`` in plain words."""
    d = a - b
    if abs(d) < NEAR:
        return "about the same as"
    return f"{abs(d):.1f} points {'below' if d < 0 else 'above'}"


def three_sentences(comp, bacterium_short: str) -> list[str]:
    """Draft three sentences from the numbers.

    Every comparison word (above / below / about the same) is computed, never
    hard-coded, so the text stays correct if the data or the bacterium change.
    The user is expected to rewrite them in their own words.
    """
    row = {r.compartment: r for r in comp.itertuples()}
    nu, pt, mt, ba = (row[k] for k in ORDER)

    s1 = (f"Nuclear DNA (chromosomes 1-5, {_size(nu.length_bp)}) is {nu.gc_pct:.1f}% GC, "
          f"{_vs(nu.gc_pct, ba.gc_pct)} {bacterium_short} ({ba.gc_pct:.1f}%).")
    s2 = (f"Chloroplast DNA ({pt.gc_pct:.1f}%) is {_vs(pt.gc_pct, nu.gc_pct)} the nuclear value, "
          f"and mitochondrial DNA ({mt.gc_pct:.1f}%) is {_vs(mt.gc_pct, nu.gc_pct)} it.")
    plant = {"nuclear": nu.gc_pct, "chloroplast": pt.gc_pct, "mitochondrial": mt.gc_pct}
    closest = max(plant, key=plant.get)  # highest plant GC% = closest to a GC-rich bacterium
    if all(v < ba.gc_pct for v in plant.values()):
        s3 = (f"All three plant genomes are more AT-rich than {bacterium_short}; "
              f"the {closest} genome comes closest.")
    else:
        s3 = f"Not every plant genome is more AT-rich than {bacterium_short}; the {closest} genome has the highest GC%."
    return [s1, s2, s3]


def submission_markdown(chrom_table, comp, genes, flc_tx, flc_exons, bacterium_name: str,
                        bacterium_short: str, release: int) -> str:
    def md(df) -> str:
        cols = list(df.columns)
        lines = ["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
        lines += ["| " + " | ".join(str(v) for v in r) + " |" for r in df.itertuples(index=False)]
        return "\n".join(lines)

    first = flc_tx.iloc[0]
    sentences = three_sentences(comp, bacterium_short)
    merged = chrom_table.merge(genes[["sequence", "protein_coding_genes"]], on="sequence", how="left")
    merged = merged[["sequence", "compartment", "length_bp", "gc_pct", "n", "protein_coding_genes"]]
    merged = merged.rename(columns={"n": "N_bases", "gc_pct": "GC_pct"})
    merged["GC_pct"] = merged["GC_pct"].round(2)  # full precision stays in the TSV files
    return f"""# Submission: Arabidopsis thaliana TAIR10 genome basics

Data: Ensembl Plants release {release} (TAIR10); comparison bacterium: {bacterium_name} (NCBI RefSeq).
GC% = (G+C)/(A+C+G+T) x 100; N bases are excluded from the denominator.

## Table 1. Chromosome length, GC% and protein-coding genes

{md(merged)}

Total protein-coding genes: {int(genes.iloc[-1]['protein_coding_genes'])}

## Table 2. GC% by compartment vs {bacterium_short}

{md(comp)}

## Three sentences (draft)

1. {sentences[0]}
2. {sentences[1]}
3. {sentences[2]}

Draft generated from the numbers above. Rewrite in your own words before submitting.

## FLC (AT5G10140)

The first transcript, {first.transcript_id} (lowest isoform number), has {int(first.n_exons)} exons.
All transcripts of the gene: {", ".join(f"{t.transcript_id} ({t.n_exons} exons)" for t in flc_tx.itertuples())}.
"""

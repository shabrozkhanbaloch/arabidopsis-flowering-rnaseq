"""Genotype checks from RNA-seq reads: FRI allele per sample and the introgressed segment.

Background. Col (Columbia) carries a broken FRIGIDA (FRI) gene. Col-FRI was made by
crossing a working FRI from another strain into Col, so Col-FRI carries a piece of
that strain's chromosome 4 around FRI. Inside that piece, Col-FRI reads differ from the
Col reference genome at many positions (SNPs and small insertions/deletions); Col reads
do not. That gives two checks that need no sample labels:

1. FRI allele: at variant sites inside FRI, does the sample carry the reference (Col)
   allele or the other strain's allele?
2. Segment: how far along chromosome 4 do the Col-FRI-specific variants extend?

Input is the table written by ``bcftools query`` (one row per variant, allele depths per
sample). All thresholds are named constants below.
"""

from __future__ import annotations

import gzip
import re
from pathlib import Path

import numpy as np

MIN_DEPTH = 4          # reads a sample needs at a site before its allele fraction is used
MIN_SITE_DEPTH = 20    # reads summed over all samples before a site is considered
HOM_ALT, HOM_REF = 0.8, 0.2   # allele-fraction cut-offs: other strain / Col
GENE_FLANK = 2_000     # bp added on each side of FRI (untranslated ends)
WINDOW = 250_000       # bp per window when tracing the segment
MIN_MARKERS = 2        # marker sites a window needs to count as "inside the segment"
MAX_GAP = 1            # empty windows tolerated inside the segment (gene-poor stretches)


def read_variants(path: str | Path):
    """Variant table -> (sites DataFrame, ref-depth matrix, alt-depth matrix).

    Matrices are sites x samples. Missing allele depths (".") become 0.
    """
    import pandas as pd

    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        header = fh.readline().rstrip("\n").lstrip("# ").split("\t")
        rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    # Header cells look like "[5]Col_NV_1:AD" (sample name comes from the read group).
    samples = [re.sub(r"^\[\d+\]", "", h).rsplit(":", 1)[0] for h in header[4:]]
    sites = pd.DataFrame([r[:4] for r in rows], columns=["pos", "ref", "alt", "qual"])
    sites["pos"] = sites["pos"].astype(int)
    sites["qual"] = sites["qual"].astype(float)
    sites["kind"] = np.where((sites["ref"].str.len() == 1) & (sites["alt"].str.len() == 1), "snp", "indel")
    sites["indel_len"] = sites["alt"].str.len() - sites["ref"].str.len()

    def depths(cell: str) -> tuple[int, int]:
        parts = cell.split(",")
        if len(parts) < 2 or "." in parts[:2]:
            return 0, 0
        return int(parts[0]), int(parts[1])

    ad = np.array([[depths(c) for c in r[4:]] for r in rows], dtype=float).reshape(len(rows), len(samples), 2)
    ref = pd.DataFrame(ad[:, :, 0], columns=samples)
    alt = pd.DataFrame(ad[:, :, 1], columns=samples)
    return sites, ref, alt


def alt_fraction(ref, alt):
    """Share of reads carrying the non-reference allele; NaN where depth < MIN_DEPTH."""
    depth = ref + alt
    return (alt / depth).where(depth >= MIN_DEPTH)


def polymorphic(frac):
    """Sites where some samples are clearly Col and others clearly the other strain.

    This removes sites where every sample differs from the reference (reference errors
    or differences of this lab's Col stock), which say nothing about FRI.
    """
    return (frac >= HOM_ALT).any(axis=1) & (frac <= HOM_REF).any(axis=1)


def call_fri(sites, ref, alt, start: int, end: int):
    """Per-sample FRI allele from pooled reads at polymorphic sites inside the gene.

    Returns (calls, sites used). calls: sample, sites_used, alt_reads, depth, alt_fraction, call.
    """
    import pandas as pd

    keep = ((sites["pos"] >= start - GENE_FLANK) & (sites["pos"] <= end + GENE_FLANK)
            & ((ref + alt).sum(axis=1) >= MIN_SITE_DEPTH))
    frac = alt_fraction(ref[keep], alt[keep])
    use = polymorphic(frac)
    r, a = ref[keep][use], alt[keep][use]
    rows = []
    for s in ref.columns:
        covered = (r[s] + a[s]) >= MIN_DEPTH
        depth, alt_n = float((r[s] + a[s])[covered].sum()), float(a[s][covered].sum())
        f = alt_n / depth if depth else np.nan
        if not depth:
            call = "no data"
        elif f >= HOM_ALT:
            call = "Col-FRI"      # other strain's FRI allele
        elif f <= HOM_REF:
            call = "Col"          # reference (Col) allele
        else:
            call = "mixed"
        rows.append({"sample": s, "sites_used": int(covered.sum()), "alt_reads": int(alt_n),
                     "depth": int(depth), "alt_fraction": round(f, 3) if depth else np.nan, "call": call})
    return pd.DataFrame(rows), sites[keep][use]


def marker_sites(sites, ref, alt, calls):
    """Sites that separate the two genotype groups (as called at FRI, not as labelled).

    A marker: mean allele fraction >= HOM_ALT in Col-FRI-called samples and <= 0.1 in
    Col-called samples, with data from at least 3 samples in each group.
    """
    a_s = list(calls.loc[calls["call"] == "Col-FRI", "sample"])
    b_s = list(calls.loc[calls["call"] == "Col", "sample"])
    out = sites.copy()
    if len(a_s) < 3 or len(b_s) < 3:
        out["frac_colfri"], out["frac_col"], out["marker"] = np.nan, np.nan, False
        return out
    frac = alt_fraction(ref, alt)
    fa, fb = frac[a_s], frac[b_s]
    out["frac_colfri"] = fa.mean(axis=1).round(3)
    out["frac_col"] = fb.mean(axis=1).round(3)
    out["marker"] = ((fa.notna().sum(axis=1) >= 3) & (fb.notna().sum(axis=1) >= 3)
                     & (out["frac_colfri"] >= HOM_ALT) & (out["frac_col"] <= 0.1))
    return out


def trace_segment(markers, anchor: int) -> tuple[int, int] | None:
    """Extent of the introgressed segment around ``anchor`` (the FRI position).

    Windows of WINDOW bp with >= MIN_MARKERS marker sites count as inside; the segment grows
    outward from the anchor window while windows are inside, tolerating MAX_GAP empty
    windows. Returns (first marker, last marker) positions, or None if the anchor window
    itself has no markers.
    """
    pos = markers.loc[markers["marker"], "pos"].to_numpy()
    if pos.size == 0:
        return None
    n_win = int(max(pos.max(), anchor) // WINDOW) + 1
    inside = np.bincount(pos // WINDOW, minlength=n_win) >= MIN_MARKERS
    k = anchor // WINDOW
    if not inside[k]:
        return None

    def walk(step: int) -> int:
        last, gap, i = k, 0, k + step
        while 0 <= i < n_win:
            if inside[i]:
                last, gap = i, 0
            else:
                gap += 1
                if gap > MAX_GAP:
                    break
            i += step
        return last

    lo, hi = walk(-1), walk(+1)
    seg = pos[(pos >= lo * WINDOW) & (pos < (hi + 1) * WINDOW)]
    return int(seg.min()), int(seg.max())


def report(calls, labels: dict, fri_sites, segment, markers, gene: str, chrom: str) -> str:
    """Plain-language summary, including any sample whose call disagrees with its label."""
    expected = {"Col": "Col", "ColFRI": "Col-FRI"}
    lines = [f"FRI ({gene}) allele per sample, from {len(fri_sites)} variant sites in and around the gene "
             f"({int((fri_sites['kind'] == 'indel').sum())} insertions/deletions).",
             "Col = reference allele (broken FRI); Col-FRI = the other strain's allele (working FRI)."]
    mism = []
    for r in calls.itertuples():
        lab = expected.get(labels.get(r.sample, ""), "?")
        flag = "" if r.call in (lab, "no data") else "   <-- label says " + lab
        if flag:
            mism.append(r.sample)
        lines.append(f"  {r.sample:<10} {r.call:<8} other-strain allele in {r.alt_reads}/{r.depth} reads{flag}")
    lines.append("All samples match their labels." if not mism else
                 f"MISMATCH: {', '.join(mism)}: the FRI allele does not match the label.")
    if segment:
        inside = markers["marker"] & markers["pos"].between(*segment)
        n_out = int(markers["marker"].sum() - inside.sum())
        lines.append(f"Introgressed segment on chromosome {chrom}: {segment[0]:,}-{segment[1]:,} bp "
                     f"({(segment[1] - segment[0]) / 1e6:.2f} Mb), traced from {int(inside.sum())} marker "
                     f"sites; {n_out} marker sites lie elsewhere on the chromosome.")
    else:
        lines.append("Introgressed segment: not traced (too few marker sites or genotype groups).")
    return "\n".join(lines)

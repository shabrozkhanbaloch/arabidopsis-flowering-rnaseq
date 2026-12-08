"""Ranked pathway analysis (A6): report and Supplementary Figure S6.

``workflow/scripts/gsea.R`` ranks every tested gene by its DESeq2 statistic and tests GO
biological processes with fgsea. This module turns those tables into:

- a plain-text report (``results/rnaseq/pathways_report.txt``): counts per comparison,
  the top processes, and the genes behind the flowering-related processes;
- Supplementary Figure S6: (a) the main processes changed by cold; (b) every process's
  shift in "Col-FRI vs Col" against "vernalised Col-FRI vs Col", which shows whether
  the difference from Col survives the cold treatment.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from arabi.figure import MM, _style
from arabi.rnaseq_figures import NS_GREY, _diverging, _save

# Words that mark a GO term as flowering-related, for highlighting in the report and figure.
FLOWER_WORDS = ("flower", "reproductive", "vernalization", "photoperiod")


def load(pathways_dir, contrasts: list[dict]):
    """{contrast name: table} for every comparison."""
    import pandas as pd

    return {c["name"]: pd.read_csv(Path(pathways_dir) / f"{c['name']}.tsv", sep="\t") for c in contrasts}


def top_terms(df, alpha: float, n: int = 8):
    """Up to ``n`` main significant terms per direction, strongest first.

    Adjusted P values tie often (the BH method produces plateaus), so ties are broken by the raw P value
    and then the GO id, which keeps the order the same on every run.
    """
    sig = df[(df["padj"] < alpha) & df["main"]].sort_values(["padj", "pval", "go_id"])
    return sig[sig["NES"] > 0].head(n), sig[sig["NES"] < 0].head(n)


def is_flowering(term: str) -> bool:
    """True for GO terms about flowering or reproduction (see FLOWER_WORDS)."""
    return any(w in str(term).lower() for w in FLOWER_WORDS)


def _short(term: str, width: int = 55) -> str:
    term = str(term)
    return term if len(term) <= width else term[: width - 1] + "…"


def compare_fri_reset(tabs: dict, fri: str, reset: str):
    """Per GO process: NES and adjusted P in the FRI effect and in vernalised Col-FRI vs Col.

    Returns (table, r, slope). r is the correlation of the two NES columns; slope is the least-squares slope
    of the vernalised comparison on the FRI effect (1 = cold changed nothing, 0 = cold removed the difference).
    Both comparisons share the same Col plants, so r is somewhat inflated by shared noise; the slope is the
    more direct measure of how much of the difference remains.
    """
    a = tabs[fri][["go_id", "term", "NES", "padj"]]
    b = tabs[reset][["go_id", "NES", "padj"]]
    both = a.merge(b, on="go_id", suffixes=("_fri", "_reset")).dropna().set_index("go_id")
    if len(both) < 3:
        return both, float("nan"), float("nan")
    r = float(np.corrcoef(both["NES_fri"], both["NES_reset"])[0, 1])
    slope = float(np.polyfit(both["NES_fri"], both["NES_reset"], 1)[0])
    return both, r, slope


def figS6_pathways(tabs: dict, cold: str, fri: str, reset: str, alpha: float, out_dir) -> tuple[float, float]:
    """S6: main processes changed by cold (a); FRI effect vs vernalised-vs-Col shift per process (b).

    Returns (r, slope) of panel b (see compare_fri_reset).
    """
    import matplotlib.pyplot as plt

    _, down_c, up_c = _diverging()
    up, down = top_terms(tabs[cold], alpha)
    rows = list(up.itertuples()) + list(down.itertuples())
    fig = plt.figure(figsize=(183 * MM, 95 * MM))

    # a: horizontal bars, normalised enrichment score; flowering terms in bold
    ax = fig.add_axes([0.29, 0.14, 0.31, 0.78])
    y = np.arange(len(rows))[::-1]
    ax.barh(y, [r.NES for r in rows], height=0.7, color=[up_c if r.NES > 0 else down_c for r in rows])
    ax.set_yticks(y, [_short(r.term) for r in rows])
    for lab, r in zip(ax.get_yticklabels(), rows):
        if is_flowering(r.term):
            lab.set_fontweight("bold")
    if not rows:
        ax.text(0.5, 0.5, "no process passes the FDR cut-off", transform=ax.transAxes, ha="center", fontsize=6)
    ax.axvline(0, color="#222222", linewidth=0.5)
    ax.set_xlabel("Enrichment score (NES)\nbelow 0: lower after cold; above 0: higher")
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    fig.text(0.01, 0.95, "a", fontsize=8, fontweight="bold")

    # b: each GO process, shift in the FRI effect against shift in vernalised Col-FRI vs Col
    both, r, slope = compare_fri_reset(tabs, fri, reset)
    sig = (both["padj_fri"] < alpha) | (both["padj_reset"] < alpha)
    ax2 = fig.add_axes([0.71, 0.14, 0.27, 0.78])
    ax2.scatter(both.loc[~sig, "NES_fri"], both.loc[~sig, "NES_reset"], s=2, c=NS_GREY, linewidths=0,
                rasterized=True, label="not significant")
    ax2.scatter(both.loc[sig, "NES_fri"], both.loc[sig, "NES_reset"], s=3, c="#555555", linewidths=0,
                rasterized=True, label=f"significant in either (FDR < {alpha:g})")
    lim = float(np.ceil(np.abs(both[["NES_fri", "NES_reset"]].to_numpy()).max())) if len(both) else 1.0
    ax2.plot([-lim, lim], [-lim, lim], color="#999999", linewidth=0.5, linestyle=(0, (3, 2)))
    ax2.set_xlim(-lim, lim)
    ax2.set_ylim(-lim, lim)
    ax2.set_aspect("equal")
    ax2.text(0.04, 0.96, f"r = {r:.2f}\nslope = {slope:.2f}", transform=ax2.transAxes, va="top", fontsize=6)
    ax2.legend(frameon=False, fontsize=5, loc="lower right", markerscale=2)
    ax2.set_xlabel("Col-FRI vs Col, not vernalised (NES)")
    ax2.set_ylabel("Vernalised Col-FRI vs Col (NES)")
    fig.text(0.65, 0.95, "b", fontsize=8, fontweight="bold")
    _save(fig, out_dir, "figureS6_pathways", both.reset_index())
    return r, slope


def reset_sentence(r: float, slope: float) -> str:
    """Plain-language reading of panel b, chosen from the numbers rather than fixed in advance."""
    nums = f"r = {r:.2f}, slope = {slope:.2f} across all processes"
    if not np.isfinite(r):
        return "Too few processes were tested in both comparisons to compare them."
    if r >= 0.7 and slope >= 0.7:
        verdict = "so most of the broad difference from Col remains after cold"
    elif slope <= 0.3:
        verdict = "so cold removes most of the broad difference from Col"
    else:
        verdict = "so cold removes part of the broad difference from Col"
    return f"Col-FRI vs Col before and after cold shift largely the same processes ({nums}), {verdict}." \
        if r >= 0.7 else f"Col-FRI vs Col before and after cold: {nums}, {verdict}."


def report(tabs: dict, contrasts: list[dict], story: dict, alpha: float, genes) -> str:
    """Plain-language summary of the pathway results."""
    cold = story["cold"]
    sym = genes["gene_symbol"].to_dict()
    lines = [f"Ranked pathway analysis: GO biological processes, fgsea, FDR < {alpha:g}.", ""]
    for c in contrasts:
        df = tabs[c["name"]]
        sig = df[df["padj"] < alpha]
        up, down = top_terms(df, alpha, n=3)
        lines.append(f"{c['label']}: {len(sig)} of {len(df)} processes shift "
                     f"({int((sig['NES'] > 0).sum())} up, {int((sig['NES'] < 0).sum())} down; "
                     f"{int(sig['main'].sum())} after removing overlaps).")
        lines.append("  top up:   " + ("; ".join(up["term"]) or "none"))
        lines.append("  top down: " + ("; ".join(down["term"]) or "none"))
    lines += ["", "Flowering-related processes changed by cold, with the genes that drive them:"]
    df = tabs[cold]
    flw = df[(df["padj"] < alpha) & df["term"].map(is_flowering)].sort_values(["padj", "pval", "go_id"])
    for row in flw.itertuples():
        lead = [sym.get(g, g) for g in str(row.leading_edge).split(";")][:10]
        lines.append(f"  {row.term} (NES {row.NES:+.2f}, FDR {row.padj:.1e}): {', '.join(lead)}")
    if flw.empty:
        lines.append("  none")
    # Does the broad Col-FRI vs Col difference survive cold? Correlation and slope over all processes, and
    # the share of processes that differ before cold (FDR < alpha) and still shift the same way after it.
    both, r, slope = compare_fri_reset(tabs, story["fri"], story["reset"])
    lines += ["", reset_sentence(r, slope)]
    before = both[both["padj_fri"] < alpha]
    if len(before):
        same = int((np.sign(before["NES_fri"]) == np.sign(before["NES_reset"])).sum())
        lines.append(f"Of the {len(before)} processes that differ before cold, {same} "
                     f"({100 * same / len(before):.0f}%) still shift the same way after cold.")
    return "\n".join(lines) + "\n"


def make_all(cfg: dict, pathways_dir, out, fig_dir) -> None:
    """Write the report and Figure S6."""
    import matplotlib

    matplotlib.use("Agg")
    import pandas as pd

    _style()
    rna = cfg["rnaseq"]
    story, alpha = rna["story"], rna["alpha"]
    tabs = load(pathways_dir, rna["contrasts"])
    genes = pd.read_csv(Path(pathways_dir).parent / "genes.tsv", sep="\t", index_col=0)
    fig_dir = Path(fig_dir)
    fig_dir.mkdir(parents=True, exist_ok=True)
    figS6_pathways(tabs, story["cold"], story["fri"], story["reset"], alpha, fig_dir)
    text = report(tabs, rna["contrasts"], story, alpha, genes)
    Path(out).write_text(text)
    print(text)

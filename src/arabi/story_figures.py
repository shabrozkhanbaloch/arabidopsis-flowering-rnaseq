"""Figures 7-9 and Supplementary Figure S3: the biological story in pictures.

Figure 7  the flowering switch: known pathway links, with the fold changes measured here
Figure 8  what cold undoes: each gene's FRI effect against its vernalisation effect
Figure 9  FLC against its target genes FT and SOC1, plant by plant
Figure S3 genotype from the reads: FRI allele per sample and the introgressed segment

Same style as the other figures (Nature widths, Liberation Sans 5-7 pt, Okabe-Ito groups,
Crameri vik for signed changes, 45 degree category labels).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from arabi.figure import MM, _italic, _style, tilt_xlabels
from arabi.rnaseq_figures import (GROUP_COLOURS, GROUP_MARKERS, NS_GREY, _diverging, _group_legend, _panel,
                                  _save, load)

LFC_LIM = 6.0   # colour-scale limit for log2 fold changes in Figure 7 (64-fold)


def _fold_text(lfc: float, padj: float, alpha: float) -> str:
    """'46x up' style label; 'n.s.' when the change is not significant."""
    if not np.isfinite(lfc) or not np.isfinite(padj) or padj >= alpha:
        return "n.s."
    f = 2 ** abs(lfc)
    return f"{f:.0f}x {'up' if lfc > 0 else 'down'}" if f >= 10 else f"{f:.1f}x {'up' if lfc > 0 else 'down'}"


# ---------------------------------------------------------------------------
# Figure 7: pathway diagram with measured changes
# ---------------------------------------------------------------------------
# Node positions (axes fraction) and kinds. Treatments are drawn differently from genes.
NODES = {
    "FRI": (0.10, 0.74, "gene"), "COLD": (0.10, 0.10, "treatment"),
    "FLC": (0.38, 0.74, "gene"), "FLM/MAF1": (0.38, 0.45, "gene"), "MAF3": (0.38, 0.22, "gene"),
    "FT": (0.66, 0.86, "gene"), "TSF": (0.66, 0.62, "gene"), "SOC1": (0.66, 0.38, "gene"),
    "AGL19": (0.66, 0.12, "gene"), "FLOWERING": (0.92, 0.49, "outcome"),
}
# Edges: (from, to, sign, source). sign +1 = promotes, -1 = represses.
# "lit" = established in the literature (references in results/figures/README.md):
#   FRI -> FLC: Michaels & Amasino 1999; Johanson et al. 2000.  cold -| FLC: Sheldon et al. 2000.
#   FLC -| FT, SOC1: Helliwell et al. 2006; Searle et al. 2006.  FLC -| TSF: Yamaguchi et al. 2005.
#   FLM -| flowering: Scortecci et al. 2001; Pose et al. 2013.  cold -> AGL19: Schonrock et al. 2006.
# "data" = seen in this data set only, drawn dashed.
EDGES = [
    ("FRI", "FLC", +1, "lit"), ("COLD", "FLC", -1, "lit"), ("COLD", "AGL19", +1, "lit"),
    ("FLC", "FT", -1, "lit"), ("FLC", "SOC1", -1, "lit"), ("FLC", "TSF", -1, "lit"),
    ("FLM/MAF1", "FLOWERING", -1, "lit"),
    ("COLD", "FLM/MAF1", -1, "data"), ("COLD", "MAF3", -1, "data"),
    ("FT", "FLOWERING", +1, "lit"), ("TSF", "FLOWERING", +1, "lit"), ("SOC1", "FLOWERING", +1, "lit"),
    ("AGL19", "FLOWERING", +1, "lit"),
]
BOX_W, BOX_H = 0.13, 0.13


def _edge(ax, a, b, sign, source):
    """Arrow (promotes) or bar-headed line (represses) between two node boxes."""
    (x0, y0, _), (x1, y1, _) = NODES[a], NODES[b]
    style = "-|>" if sign > 0 else "-["
    ax.annotate("", xy=(x1 - BOX_W / 2 - 0.006, y1), xytext=(x0 + BOX_W / 2 + 0.004, y0),
                xycoords="axes fraction",
                # Repression: flat T-bar (lengthB=0). Promotion: filled arrow head.
                arrowprops=dict(arrowstyle=f"{style},widthB=0.5,lengthB=0" if sign < 0 else f"{style},head_width=0.18,head_length=0.35",
                                color="#444444", linewidth=0.6, linestyle=(0, (3, 2)) if source == "data" else "-",
                                shrinkA=0, shrinkB=0, connectionstyle="arc3,rad=0.0"))


def fig7_pathway(data, cfg, out_dir):
    """Figure 7: known flowering-pathway links, each gene box showing the measured changes."""
    import matplotlib.pyplot as plt
    import pandas as pd
    from matplotlib.colors import Normalize
    from matplotlib.patches import FancyBboxPatch

    vik, _, _ = _diverging()
    norm = Normalize(-LFC_LIM, LFC_LIM)
    story, alpha = cfg["story"], cfg["alpha"]
    names = {v: k for k, v in cfg["pathway_genes"].items()}       # display name -> gene id
    de = {k: data["de"][story[k]].set_index("gene_id") for k in ("fri", "cold")}

    fig = plt.figure(figsize=(183 * MM, 95 * MM))
    ax = fig.add_axes([0.02, 0.04, 0.84, 0.86])
    ax.set_axis_off()
    cax = fig.add_axes([0.89, 0.30, 0.012, 0.40])
    for e in EDGES:
        _edge(ax, *e)

    rows = []
    for name, (x, y, kind) in NODES.items():
        if kind != "gene":
            label = "Winter cold\n(vernalisation)" if name == "COLD" else "Flowering"
            ax.add_patch(FancyBboxPatch((x - BOX_W / 2, y - BOX_H / 2), BOX_W, BOX_H, transform=ax.transAxes,
                                        boxstyle="round,pad=0.005,rounding_size=0.03",
                                        facecolor="#EEEEEE" if kind == "treatment" else "white",
                                        edgecolor="#444444", linewidth=0.6))
            ax.text(x, y, label, ha="center", va="center", fontsize=6, transform=ax.transAxes,
                    fontweight="bold" if kind == "outcome" else "normal")
            continue
        gid = names[name]
        ax.add_patch(FancyBboxPatch((x - BOX_W / 2, y - BOX_H / 2), BOX_W, BOX_H, transform=ax.transAxes,
                                    boxstyle="round,pad=0.005,rounding_size=0.015", facecolor="white",
                                    edgecolor="#444444", linewidth=0.6))
        ax.text(x, y + BOX_H * 0.27, _italic(name), ha="center", va="center", fontsize=6.5, transform=ax.transAxes)
        # Two coloured cells: left = effect of FRI, right = effect of cold.
        for j, k in enumerate(("fri", "cold")):
            r = de[k].loc[gid] if gid in de[k].index else None
            lfc = float(r.log2FC) if r is not None else np.nan
            p = float(r.padj_any_change) if r is not None else np.nan
            sig = np.isfinite(p) and p < alpha
            cx = x - BOX_W / 2 + 0.008 + j * (BOX_W - 0.016) / 2
            cw, ch = (BOX_W - 0.016) / 2 - 0.004, BOX_H * 0.42
            ax.add_patch(plt.Rectangle((cx, y - BOX_H / 2 + 0.012), cw, ch, transform=ax.transAxes,
                                       facecolor=vik(norm(np.clip(lfc, -LFC_LIM, LFC_LIM))) if sig else "white",
                                       edgecolor="#999999", linewidth=0.3))
            txt = _fold_text(lfc, p, alpha)
            dark = sig and abs(lfc) > LFC_LIM * 0.45
            ax.text(cx + cw / 2, y - BOX_H / 2 + 0.012 + ch / 2, txt, ha="center", va="center", fontsize=4.6,
                    color="white" if dark else "#222222", transform=ax.transAxes)
            rows.append({"gene": name, "gene_id": gid, "effect": k, "log2FC": lfc, "padj_any_change": p})

    # Key: what the two cells mean, and the line styles.
    ax.text(0.02, 0.985, "In each gene box: left cell = effect of FRI (Col-FRI vs Col); right cell = effect of "
            "cold (vernalised vs not vernalised Col-FRI). n.s. = not significant.",
            transform=ax.transAxes, fontsize=5, va="top")
    ax.text(0.02, 0.94, "Arrow = promotes;  bar = represses;  solid = known from earlier studies;  "
            "dashed = seen in this data only.", transform=ax.transAxes, fontsize=5, va="top")
    sm = plt.cm.ScalarMappable(norm=norm, cmap=vik)
    cb = fig.colorbar(sm, cax=cax, ticks=[-6, -3, 0, 3, 6])
    cb.ax.set_yticklabels(["64x down", "8x down", "no change", "8x up", "64x up"])
    cb.set_label("Measured change", fontsize=5)
    cb.ax.tick_params(labelsize=5, width=0.4, length=2)
    cb.outline.set_linewidth(0.4)
    _save(fig, out_dir, "figure7_flowering_pathway", pd.DataFrame(rows))


# ---------------------------------------------------------------------------
# Figure 8: FRI effect versus cold effect for every gene
# ---------------------------------------------------------------------------
def fig8_fri_vs_cold(flc_dep, cfg, out_dir, n_labels: int = 12):
    """Figure 8: genes FRI changes and cold changes back fall along the falling diagonal."""
    import matplotlib.pyplot as plt
    import pandas as pd
    from matplotlib.lines import Line2D

    _, down_c, up_c = _diverging()
    df = flc_dep.dropna(subset=["log2FC_shrunk_fri", "log2FC_shrunk_cold"]).copy()
    df["x"], df["y"] = df["log2FC_shrunk_fri"], df["log2FC_shrunk_cold"]
    fol = df[(df["class"] == "FLC-dependent") & (df["pattern"] == "follows FLC")]
    opp = df[(df["class"] == "FLC-dependent") & (df["pattern"] == "opposite to FLC")]
    seg = df[df["class"] == "segment"]
    loc = df[df["class"] == "FLC locus"]

    # Axis limits follow the data (with a margin) instead of a symmetric square, so no space is wasted on
    # the two empty quadrants. Equal scales on both axes keep the diagonal at 45 degrees.
    pad = 0.8
    x0, x1 = float(df["x"].min()) - pad, float(df["x"].max()) + pad
    y0, y1 = float(df["y"].min()) - pad, float(df["y"].max()) + pad
    # Figure height = axes height (fixed by the equal scales) + room for the legend above and labels below.
    # 120 mm (1.5 journal columns) so it shows at the same scale as the 183 mm figures without looking small;
    # margins are fixed in mm so only the plotting area grows.
    width = 120 * MM
    left, right = 14 * MM / width, 1 - 4 * MM / width
    ax_h = width * (right - left) * (y1 - y0) / (x1 - x0)
    legend_h, bottom_h = 18 * MM, 17 * MM
    height = ax_h + legend_h + bottom_h
    fig, ax = plt.subplots(figsize=(width, height))
    fig.subplots_adjust(left=left, right=right, bottom=bottom_h / height, top=1 - legend_h / height)
    lo, hi = min(x0, -y1), max(x1, -y0)
    ax.plot([lo, hi], [-lo, -hi], color="#999999", linewidth=0.5, linestyle=(0, (3, 2)), zorder=1)
    ax.axhline(0, color="#DDDDDD", linewidth=0.4, zorder=0)
    ax.axvline(0, color="#DDDDDD", linewidth=0.4, zorder=0)
    ax.scatter(df["x"], df["y"], s=2, c=NS_GREY, linewidths=0, rasterized=True, zorder=2)
    ax.scatter(fol["x"], fol["y"], s=10, c=[up_c], linewidths=0, zorder=4)
    ax.scatter(opp["x"], opp["y"], s=10, c=[down_c], linewidths=0, zorder=4)
    ax.scatter(seg["x"], seg["y"], s=10, facecolors="white", edgecolors="#222222", linewidths=0.5, zorder=3)
    ax.scatter(loc["x"], loc["y"], s=12, marker="D", facecolors="white", edgecolors=[up_c], linewidths=0.7,
               zorder=4)
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect("equal")
    ax.set_xlabel(r"Effect of FRI, log$_2$ fold change" + "\n(Col-FRI vs Col)")
    ax.set_ylabel(r"Effect of cold, log$_2$ fold change" + "\n(vernalised vs not, Col-FRI)")
    ax.text(x0 + 0.3, y1 - 0.3, "down with FRI,\nup after cold", ha="left", va="top", fontsize=5, color="#555555")
    ax.text(x1 - 0.3, -0.3, "up with FRI,\ndown after cold", ha="right", va="top", fontsize=5,
            color="#555555")

    # Name the pathway genes plus the strongest reversed genes. Labels of each quadrant sit in one column,
    # stacked in the same order as their points, so the leader lines never cross.
    named = set(cfg["pathway_genes"])
    lab = df[df["class"] != ""].nsmallest(n_labels, "padj_any_change_fri")
    lab = pd.concat([lab, df[df["gene_id"].isin(named) & (df["class"] != "")]]).drop_duplicates("gene_id")
    gap = (y1 - y0) * 0.055                     # minimum vertical distance between two labels
    for side in (lab[lab["x"] < 0], lab[lab["x"] >= 0]):
        if side.empty:
            continue
        # Label column left of the leftmost point. Right-hand points sit next to the diagonal, so their
        # labels move further left, into the empty lower-left quadrant.
        if side["x"].max() < 0:   # upper left: also keep the labels clear of the diagonal (y = -x)
            col_x = min(float(side["x"].min()) - 1.2, -float(side["y"].max()) - 0.4)
        else:
            col_x = float(side["x"].min()) - 3.0
        last = np.inf
        for r in side.sort_values("y", ascending=False).itertuples():
            ty = min(r.y, last - gap)
            last = ty
            sym = cfg["pathway_genes"].get(r.gene_id, r.gene_symbol)
            ax.annotate(_italic(sym) if sym != r.gene_id else sym, (r.x, r.y), xytext=(col_x, ty), fontsize=4.8,
                        ha="right", va="center",
                        arrowprops=dict(arrowstyle="-", linewidth=0.3, color="#666666", shrinkA=1, shrinkB=1.5))
    handles = [Line2D([], [], marker="o", linestyle="", markersize=4, markerfacecolor=up_c, markeredgewidth=0,
                      label=f"Follow FLC: up with FRI, down after cold ({len(fol)})"),
               Line2D([], [], marker="o", linestyle="", markersize=4, markerfacecolor=down_c, markeredgewidth=0,
                      label=f"Opposite to FLC ({len(opp)})"),
               Line2D([], [], marker="o", linestyle="", markersize=4, markerfacecolor="white",
                      markeredgecolor="#222222", markeredgewidth=0.5,
                      label=f"Same pattern, but inside the other strain's DNA segment ({len(seg)})"),
               Line2D([], [], marker="D", linestyle="", markersize=3.5, markerfacecolor="white",
                      markeredgecolor=up_c, markeredgewidth=0.7,
                      label=f"Other transcript from the FLC gene itself ({len(loc)})"),
               Line2D([], [], marker="o", linestyle="", markersize=3, markerfacecolor=NS_GREY, markeredgewidth=0,
                      label="All other genes (uncertain changes are pulled to 0, hence the cross)")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.02, 0.995), frameon=False, fontsize=5)
    cols = ["gene_id", "gene_symbol", "x", "y", "class", "pattern", "padj_any_change_fri", "padj_any_change_cold"]
    _save(fig, out_dir, "figure8_fri_vs_cold",
          df[cols].rename(columns={"x": "log2FC_shrunk_fri", "y": "log2FC_shrunk_cold"}))


# ---------------------------------------------------------------------------
# Figure 9: FLC versus FT and SOC1 per plant
# ---------------------------------------------------------------------------
def _spearman(x, y) -> float:
    """Spearman rank correlation without scipy: Pearson correlation of the ranks."""
    import pandas as pd

    return float(pd.Series(x).rank().corr(pd.Series(y).rank()))


def fig9_flc_targets(data, cfg, labels, out_dir, flagged: list[str] | None = None):
    """Figure 9: per plant, more FLC goes with less FT and SOC1."""
    import matplotlib.pyplot as plt
    import pandas as pd

    ids = {v: k for k, v in cfg["pathway_genes"].items()}
    cd = data["coldata"].set_index("sample")
    lv = np.log2(data["norm"].loc[[ids["FLC"], ids["FT"], ids["SOC1"]], cd.index] + 1)
    fig, axes = plt.subplots(1, 2, figsize=(183 * MM, 72 * MM))
    fig.subplots_adjust(left=0.08, right=0.98, bottom=0.17, top=0.80, wspace=0.28)
    rows = []
    for ax, target, letter in zip(axes, ("FT", "SOC1"), "ab"):
        x, y = lv.loc[ids["FLC"]], lv.loc[ids[target]]
        for s in cd.index:
            g = cd.loc[s, "group"]
            ax.scatter(x[s], y[s], s=16, marker=GROUP_MARKERS[g], c=GROUP_COLOURS[g], linewidths=0, zorder=3)
            rows.append({"sample": s, "group": g, "log2_FLC": x[s], f"log2_{target}": y[s]})
        for s in flagged or []:
            if s in x.index:
                ax.annotate(s, (x[s], y[s]), xytext=(4, 4), textcoords="offset points", fontsize=4.8,
                            color="#444444")
        rho = _spearman(x, y)
        ax.set_title(f"{_italic('FLC')} vs {_italic(target)}:  Spearman ρ = {rho:.2f}  (n = {len(x)} plants)",
                     fontsize=6, pad=4)
        ax.set_xlabel(r"$\it{FLC}$, log$_2$(normalised count + 1)")
        ax.set_ylabel(rf"$\it{{{target}}}$, log$_2$(normalised count + 1)")
        _panel(ax, letter, -0.14)
    _group_legend(fig, labels, loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.0))
    src = pd.DataFrame(rows).groupby(["sample", "group"], as_index=False).first()
    _save(fig, out_dir, "figure9_flc_vs_targets", src)


# ---------------------------------------------------------------------------
# Supplementary Figure S3: genotype from the reads
# ---------------------------------------------------------------------------
def figS3_genotype(calls, sites, segment: tuple[int, int] | None, fri_pos: int, groups: dict, labels, out_dir,
                   flagged: list[str] | None = None):
    """S3: (a) FRI allele per sample; (b) Col-FRI-specific variants along chromosome 4.

    ``groups`` maps every sample (including any left out of the statistics) to its labelled group.
    """
    import matplotlib.pyplot as plt

    from arabi.genotype import HOM_ALT, HOM_REF

    order = [s for s in groups if s in set(calls["sample"])]
    c = calls.set_index("sample").loc[order]
    fig, (ax_a, ax_b) = plt.subplots(2, 1, figsize=(183 * MM, 110 * MM),
                                     gridspec_kw={"height_ratios": [1, 1], "hspace": 0.75})
    fig.subplots_adjust(left=0.09, right=0.98, bottom=0.12, top=0.90)
    for i, s in enumerate(order):
        g = groups[s]
        ax_a.scatter(i, c.loc[s, "alt_fraction"], s=18, marker=GROUP_MARKERS[g], c=GROUP_COLOURS[g],
                     linewidths=0, zorder=3)
        if s in (flagged or []):
            ax_a.annotate(f"{s}: labelled Col,\ncarries working FRI", (i, c.loc[s, "alt_fraction"]),
                          xytext=(i, 0.55), ha="center", fontsize=4.8, color="#444444",
                          arrowprops=dict(arrowstyle="-", linewidth=0.3, color="#666666"))
    for v in (HOM_REF, HOM_ALT):
        ax_a.axhline(v, color="#999999", linewidth=0.4, linestyle=(0, (3, 2)))
    ax_a.set_xticks(range(len(order)), order, fontsize=4.8)
    tilt_xlabels(ax_a)
    ax_a.set_xlim(-0.6, len(order) - 0.4)
    ax_a.set_ylim(-0.05, 1.05)
    ax_a.set_ylabel("Reads with the other\nstrain's FRI allele (share)")
    ax_a.text(len(order) - 0.5, 0.86, "working FRI (Col-FRI)", ha="right", va="center", fontsize=5, color="#555555")
    ax_a.text(len(order) - 0.5, 0.12, "broken FRI (Col)", ha="right", va="center", fontsize=5, color="#555555")
    _panel(ax_a, "a", -0.07)

    # One value per variant site: how much more often Col-FRI plants carry the non-reference spelling
    # than Col plants. About 1 inside the inherited segment, about 0 elsewhere (including sites where
    # every plant differs from the reference genome).
    ok = sites.dropna(subset=["frac_colfri", "frac_col"])
    mb, diff = ok["pos"] / 1e6, ok["frac_colfri"] - ok["frac_col"]
    if segment:
        ax_b.axvspan(segment[0] / 1e6, segment[1] / 1e6, color="#EEEEEE", zorder=0, linewidth=0)
        ax_b.text(segment[1] / 1e6 + 0.15, 0.93, f"other strain's DNA in Col-FRI\n"
                  f"({segment[0] / 1e6:.2f}-{segment[1] / 1e6:.2f} Mb)", ha="left", va="top", fontsize=5,
                  color="#555555")
    ax_b.scatter(mb, diff, s=2.5, c="#333333", linewidths=0, rasterized=True, zorder=2)
    ax_b.axhline(0, color="#DDDDDD", linewidth=0.4, zorder=1)
    ax_b.axvline(fri_pos / 1e6, color=GROUP_COLOURS["FRI_NV"], linewidth=0.6, zorder=1)
    ax_b.text(fri_pos / 1e6, 1.09, _italic("FRI"), ha="center", va="bottom", fontsize=5,
              color=GROUP_COLOURS["FRI_NV"])
    ax_b.set_ylim(-1.05, 1.05)
    ax_b.set_xlim(0, mb.max() * 1.01 if len(mb) else 1)
    ax_b.set_xlabel("Position on chromosome 4 (million base pairs)")
    ax_b.set_ylabel("Other-strain spelling:\nCol-FRI share minus Col share")
    _panel(ax_b, "b", -0.07)
    _group_legend(fig, labels, loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.0))
    _save(fig, out_dir, "figureS3_genotype", calls)


def make_all(cfg: dict, deseq_dir, flc_dep_path, geno_dir, out_dir) -> None:
    """Draw Figures 7-9 and S3."""
    import pandas as pd

    _style()
    rna = cfg["rnaseq"]
    out_dir, geno_dir = Path(out_dir), Path(geno_dir)
    data = load(deseq_dir, rna["contrasts"])
    flc_dep = pd.read_csv(flc_dep_path, sep="\t", keep_default_na=False, na_values=["NA", "nan", ""])
    flc_dep[["class", "pattern"]] = flc_dep[["class", "pattern"]].fillna("")   # empty = not in the set
    calls = pd.read_csv(geno_dir / "fri_genotype.tsv", sep="\t")
    sites = pd.read_csv(geno_dir / "marker_sites.tsv", sep="\t")
    bed = (geno_dir / "introgression.bed").read_text().split()
    segment = (int(bed[1]) + 1, int(bed[2])) if bed else None
    # Samples whose FRI allele disagrees with their label (named in Figure 9).
    expected = {"Col": "Col", "ColFRI": "Col-FRI"}
    flagged = [r.sample for r in calls.itertuples() if r.call in ("Col", "Col-FRI") and r.call != expected.get(r.label)]
    fri = flc_dep.set_index("gene_id").loc[rna["fri_gene"]]   # FRI is expressed, so it is always tested
    fri_pos = int((fri.start + fri.end) // 2)

    fig7_pathway(data, rna, out_dir)
    fig8_fri_vs_cold(flc_dep, rna, out_dir)
    fig9_flc_targets(data, rna, rna["group_labels"], out_dir, flagged)
    # Groups for every sequenced sample, including any left out of the statistics.
    if "samples" in rna:
        sheet = pd.read_csv(rna["samples"], sep="\t", comment="#")
        groups = dict(zip(sheet["sample"], sheet["group"]))
    else:
        groups = dict(zip(data["coldata"]["sample"], data["coldata"]["group"]))
    figS3_genotype(calls, sites, segment, fri_pos, groups, rna["group_labels"], out_dir, flagged)

"""RNA-seq figures (Figures 2-6, S1, S2) in the same journal style as Figure 1.

Colour rules
------------
* Groups: Okabe-Ito blue / vermillion / bluish green, validated for
  colour-blind separation and contrast. Each group also has its own marker
  shape and is named in the legend, so colour is never the only cue.
* Continuous values: Crameri scientific colour maps (Crameri, Shephard &
  Heron 2020, Nat. Commun. 11:5444). ``batlow`` (sequential) for distances,
  ``vik`` (diverging, symmetric limits around 0) for z-scores and
  up/down regulation. Both are perceptually uniform and colour-blind safe.

Every figure is saved as PDF + SVG (editable text) and 600 dpi PNG, with the
plotted numbers in ``<name>_source_data.tsv``.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from arabi.figure import MM, _italic, _style, tilt_xlabels

GROUP_COLOURS = {"Col_NV": "#0072B2", "FRI_NV": "#D55E00", "FRI_V": "#009E73"}
GROUP_MARKERS = {"Col_NV": "o", "FRI_NV": "s", "FRI_V": "^"}
NS_GREY = "#BBBBBB"


def _diverging():
    """Crameri vik plus its two poles (used for 'down' and 'up')."""
    from cmcrameri import cm

    return cm.vik, cm.vik(0.12), cm.vik(0.88)


def _save(fig, out_dir: Path, name: str, source=None):
    """Write PDF, SVG and PNG (no timestamps, see arabi.figure.save) and the plotted numbers as TSV."""
    from arabi.figure import save

    for ext in ("pdf", "svg", "png"):
        save(fig, out_dir / f"{name}.{ext}")
    if source is not None:
        source.to_csv(out_dir / f"{name}_source_data.tsv", sep="\t", index=False)
    import matplotlib.pyplot as plt

    plt.close(fig)


def _panel(ax, letter: str, x: float = -0.12):
    ax.text(x, 1.04, letter, transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom")


def _group_legend(fig_or_ax, labels: dict, **kw):
    from matplotlib.lines import Line2D

    handles = [Line2D([], [], marker=GROUP_MARKERS[g], color=GROUP_COLOURS[g], linestyle="", markersize=4,
                      label=f"{labels[g]}") for g in GROUP_COLOURS]
    return fig_or_ax.legend(handles=handles, frameon=False, **kw)


# ---------------------------------------------------------------------------
# Data loading
# ---------------------------------------------------------------------------

def load(deseq_dir: str | Path, contrasts: list[dict]):
    """Read DESeq2 outputs into a dict of DataFrames."""
    import pandas as pd

    d = Path(deseq_dir)
    data = {
        "vst": pd.read_csv(d / "vst.tsv", sep="\t", index_col=0),
        "norm": pd.read_csv(d / "normalized_counts.tsv", sep="\t", index_col=0),
        "coldata": pd.read_csv(d / "coldata.tsv", sep="\t"),
        "dispersion": pd.read_csv(d / "dispersion.tsv", sep="\t"),
        "summary": pd.read_csv(d / "summary.tsv", sep="\t"),
        "de": {c["name"]: pd.read_csv(d / f"{c['name']}.tsv", sep="\t") for c in contrasts},
    }
    return data


def pca(vst, n_top: int = 500):
    """PCA on the ``n_top`` most variable genes (as DESeq2's plotPCA).
    Returns (scores DataFrame with PC1/PC2, % variance explained per PC)."""
    import pandas as pd

    top = vst.loc[vst.var(axis=1).sort_values(ascending=False).index[:n_top]]
    x = (top.T - top.T.mean()).to_numpy()            # samples x genes, centred per gene
    u, s, vt = np.linalg.svd(x, full_matrices=False)
    # The sign of each PC is arbitrary and can differ between maths libraries. Fix it: the gene with the
    # largest loading on a PC always loads positively, so the figures and reported r values never flip.
    flip = np.sign(vt[np.arange(len(vt)), np.abs(vt).argmax(axis=1)])
    u, vt = u * flip, vt * flip[:, None]
    var = s ** 2 / np.sum(s ** 2) * 100
    scores = pd.DataFrame({"sample": top.columns, "PC1": u[:, 0] * s[0], "PC2": u[:, 1] * s[1]})
    return scores, var


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------

def fig2_read_qc(qc, labels, min_mapped, out_dir):
    """Figure 2: read pairs per sample (a) and % reads mapped (b)."""
    import matplotlib.pyplot as plt

    fig, (ax_a, ax_b) = plt.subplots(2, 1, figsize=(183 * MM, 95 * MM), sharex=True,
                                     gridspec_kw={"hspace": 0.18})
    x = np.arange(len(qc))
    colours = [GROUP_COLOURS[g] for g in qc["group"]]
    ax_a.bar(x, qc["read_pairs_trimmed"] / 1e6, color=colours, width=0.7, edgecolor="white", linewidth=0.4)
    ax_a.set_ylabel("Read pairs after\ntrimming (millions)")
    ax_a.set_ylim(0, qc["read_pairs_trimmed"].max() / 1e6 * 1.15)
    ax_b.bar(x, qc["pct_mapped"], color=colours, width=0.7, edgecolor="white", linewidth=0.4)
    ax_b.axhline(min_mapped, color="#555555", linewidth=0.5, linestyle=(0, (3, 2)))
    ax_b.text(len(qc) - 0.4, min_mapped + 1.5, f"QC threshold {min_mapped:g}%", ha="right", fontsize=5,
              color="#555555", bbox=dict(facecolor="white", edgecolor="none", pad=0.6))
    ax_b.set_ylabel("Reads assigned to\ntranscripts (%)")
    ax_b.set_ylim(0, 100)
    ax_b.set_xticks(x, qc["sample"])
    tilt_xlabels(ax_b)
    ax_b.set_xlim(-0.6, len(qc) - 0.4)
    for ax in (ax_a, ax_b):
        ax.tick_params(axis="x", length=0)
    _panel(ax_a, "a", -0.07)
    _panel(ax_b, "b", -0.07)
    _group_legend(fig, labels, loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.0))
    fig.subplots_adjust(left=0.08, right=0.99, top=0.9, bottom=0.17)
    src = qc[["sample", "group", "read_pairs_trimmed", "pct_mapped"]]
    _save(fig, out_dir, "figure2_read_qc", src)


def fig3_similarity(data, labels, out_dir):
    """Figure 3: PCA (a) and sample-to-sample distance heatmap (b)."""
    import matplotlib.pyplot as plt
    import pandas as pd
    from cmcrameri import cm
    from matplotlib.lines import Line2D

    cd = data["coldata"].set_index("sample")
    scores, var = pca(data["vst"])
    scores = scores.join(cd, on="sample")
    dates = sorted(cd["date"].unique())
    fills = {dates[0]: True, dates[-1]: False}   # filled = first sampling day, open = second

    fig = plt.figure(figsize=(183 * MM, 82 * MM))
    ax_a = fig.add_axes([0.07, 0.14, 0.36, 0.72])
    ax_b = fig.add_axes([0.55, 0.14, 0.31, 0.72])
    cax = fig.add_axes([0.925, 0.30, 0.012, 0.4])

    for r in scores.itertuples():
        c = GROUP_COLOURS[r.group]
        ax_a.scatter(r.PC1, r.PC2, s=18, marker=GROUP_MARKERS[r.group], linewidths=0.7,
                     facecolors=c if fills[r.date] else "white", edgecolors=c, zorder=3)
    # No in-plot group labels: the groups overlap, so a label would sit on another group's points.
    # The shared legend above the figure names each colour and shape.
    ax_a.set_xlabel(f"PC1 ({var[0]:.0f}% of variation)")
    ax_a.set_ylabel(f"PC2 ({var[1]:.0f}% of variation)")
    ax_a.axhline(0, color="#DDDDDD", linewidth=0.4, zorder=1)
    ax_a.axvline(0, color="#DDDDDD", linewidth=0.4, zorder=1)
    date_handles = [Line2D([], [], marker="o", linestyle="", color="#555555", markerfacecolor=f, markersize=4,
                           label=f"Sampled {d}") for d, f in ((dates[0], "#555555"), (dates[-1], "white"))]
    # Date legend sits above the plot area so it can never cover a point.
    ax_a.legend(handles=date_handles, frameon=False, fontsize=5, ncol=2, loc="lower right",
                bbox_to_anchor=(1.0, 1.0), borderaxespad=0.2)

    # Distance heatmap. coldata follows the sample sheet, which is already ordered by group.
    order = cd.index
    v = data["vst"][order]
    dist = np.sqrt(((v.T.to_numpy()[:, None, :] - v.T.to_numpy()[None, :, :]) ** 2).sum(axis=2))
    # Colour scale starts at the closest pair of *different* samples; the zero diagonal
    # (each sample against itself) would otherwise use up the dark end of the scale.
    off = dist[~np.eye(len(dist), dtype=bool)]
    im = ax_b.imshow(dist, cmap=cm.batlow, interpolation="nearest", vmin=np.floor(off.min()), vmax=off.max())
    ax_b.set_xticks(range(len(order)), order, fontsize=4)
    tilt_xlabels(ax_b)
    ax_b.set_yticks(range(len(order)), order, fontsize=4)
    ax_b.tick_params(length=0)
    for spine in ax_b.spines.values():
        spine.set_visible(False)
    # Group colour strips on the top and right edges, clear of the sample names.
    n = len(order)
    for i, s in enumerate(order):
        c = GROUP_COLOURS[cd.loc[s, "group"]]
        ax_b.add_patch(plt.Rectangle((i - 0.5, -1.2), 1, 0.5, color=c, clip_on=False))
        ax_b.add_patch(plt.Rectangle((n - 0.5 + 0.2, i - 0.5), 0.5, 1, color=c, clip_on=False))
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("Distance between samples\n(dark = more similar)", fontsize=5)
    cb.ax.tick_params(labelsize=5, width=0.4, length=2)
    cb.outline.set_linewidth(0.4)
    _panel(ax_a, "a", -0.16)
    _panel(ax_b, "b", -0.2)
    _group_legend(fig, labels, loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.0))
    src = pd.concat([scores.assign(kind="pca")[["kind", "sample", "group", "date", "PC1", "PC2"]]])
    pd.DataFrame(dist, index=order, columns=order).to_csv(out_dir / "figure3_distance_matrix.tsv", sep="\t")
    _save(fig, out_dir, "figure3_sample_similarity", src)


def _top_labels(df, n: int, always: list[str]):
    sig = df[df["significant"]].nsmallest(n, "padj")
    extra = df[df["gene_id"].isin(always)]
    return df.loc[sorted(set(sig.index) | set(extra.index))]


def _label_points(ax, lab, xcol: str, ycol: str = "neglog10_padj", min_gap: float = 0.06):
    """Name a few points without overlapping labels.

    ``xcol``/``ycol`` are the plotted columns. Labels are placed from the
    highest point down; a label that would land within ``min_gap`` (fraction
    of the axes) of an earlier one is pushed down in steps and joined to its
    point by a thin line.
    """
    ax.figure.canvas.draw()                       # needed for data -> axes coordinates
    to_axes = ax.transAxes.inverted().transform
    placed: list[tuple[float, float]] = []
    for r in lab.sort_values(ycol, ascending=False).itertuples():
        px, py_ = getattr(r, xcol), getattr(r, ycol)
        x, y = to_axes(ax.transData.transform((px, py_)))
        left = x > 0.5                              # labels point inwards, away from the edge
        tx, ty = (x - 0.03 if left else x + 0.03), y + 0.02
        while any(abs(ty - py) < min_gap and abs(tx - px) < 0.25 for px, py in placed):
            ty -= min_gap
        placed.append((tx, ty))
        ax.annotate(_italic(r.gene_symbol), (px, py_), xytext=(tx, ty),
                    textcoords="axes fraction", fontsize=5, ha="right" if left else "left", va="center",
                    arrowprops=dict(arrowstyle="-", linewidth=0.3, color="#666666", shrinkA=0, shrinkB=1.5))


def fig4_volcano(data, contrasts, alpha, lfc, control_gene, out_dir):
    """Figure 4: volcano plot for each contrast."""
    import matplotlib.pyplot as plt
    import pandas as pd

    _, down_c, up_c = _diverging()
    fig, axes = plt.subplots(1, len(contrasts), figsize=(183 * MM, 72 * MM), sharey=False,
                             gridspec_kw={"wspace": 0.32})
    frames = []
    for ax, ct, letter in zip(axes, contrasts, "abc"):
        df = data["de"][ct["name"]].dropna(subset=["padj"]).copy()
        df["neglog10_padj"] = -np.log10(df["padj"].clip(lower=1e-300))
        # x = the fold change that was tested (not the shrunken one), so every coloured
        # dot lies outside the +/- lfc lines. The axis always covers every significant gene;
        # only rare extreme non-significant values (weak genes) are drawn at the edge.
        lim = np.nanmax([abs(df["log2FC"]).quantile(0.999), abs(df.loc[df.significant, "log2FC"]).max(), lfc * 2])
        df["x"] = df["log2FC"].clip(-lim, lim)
        colours = df["direction"].map({"up": up_c, "down": down_c, "ns": NS_GREY})
        order = df["direction"].map({"ns": 0, "down": 1, "up": 1}).sort_values().index  # coloured on top
        ax.scatter(df.loc[order, "x"], df.loc[order, "neglog10_padj"], s=2.5,
                   c=list(colours[order]), linewidths=0, rasterized=True)
        ax.axhline(-np.log10(alpha), color="#777777", linewidth=0.4, linestyle=(0, (3, 2)))
        for v in (-lfc, lfc):
            ax.axvline(v, color="#777777", linewidth=0.4, linestyle=(0, (3, 2)))
        ax.set_xlim(-lim * 1.08, lim * 1.08)
        _label_points(ax, _top_labels(df, 5, [control_gene]), xcol="x")
        n_up, n_down = int((df.direction == "up").sum()), int((df.direction == "down").sum())
        # Counts go in the title, where they cannot collide with points or labels.
        ax.set_title(f"{ct['label']}\n{n_down:,} down · {n_up:,} up", fontsize=6, pad=6)
        ax.set_xlabel(r"log$_2$ fold change")
        ax.set_ylabel(r"$-$log$_{10}$ adjusted P ($>$2-fold test)")
        _panel(ax, letter, -0.2)
        frames.append(df.assign(contrast=ct["name"])[["contrast", "gene_id", "gene_symbol", "log2FC",
                                                      "padj", "direction"]])
    from matplotlib.lines import Line2D

    handles = [Line2D([], [], marker="o", linestyle="", color=c, markersize=3, label=l)
               for c, l in ((down_c, "Lower in the first-named group"), (up_c, "Higher in the first-named group"),
                            (NS_GREY, "Not significant"))]
    fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 1.0))
    fig.subplots_adjust(left=0.07, right=0.99, top=0.8, bottom=0.15)
    _save(fig, out_dir, "figure4_volcano", pd.concat(frames))


def fig5_markers(data, markers: dict, labels, contrasts, out_dir):
    """Figure 5: expression of marker genes in every sample, by group."""
    import matplotlib.pyplot as plt
    import pandas as pd

    cd = data["coldata"]
    groups = list(GROUP_COLOURS)
    fig, axes = plt.subplots(1, len(markers), figsize=(183 * MM, 62 * MM), gridspec_kw={"wspace": 0.45})
    rng = np.random.default_rng(1)        # fixed seed: identical jitter on every run
    rows = []
    for ax, (gid, sym), letter in zip(axes, markers.items(), "abcd"):
        if gid not in data["norm"].index:
            ax.text(0.5, 0.5, f"{sym}: below the\nexpression filter", transform=ax.transAxes, ha="center",
                    fontsize=5)
            ax.set_axis_off()
            continue
        y_all = np.log2(data["norm"].loc[gid] + 1)
        for i, g in enumerate(groups):
            samples = cd.loc[cd["group"] == g, "sample"]
            y = y_all[samples].to_numpy()
            x = i + rng.uniform(-0.15, 0.15, len(y))
            ax.scatter(x, y, s=10, marker=GROUP_MARKERS[g], color=GROUP_COLOURS[g], linewidths=0, zorder=3)
            ax.hlines(np.median(y), i - 0.3, i + 0.3, color="#222222", linewidth=0.8, zorder=4)
            rows += [{"gene_id": gid, "gene_symbol": sym, "group": g, "sample": s, "log2_norm_count_plus1": v}
                     for s, v in zip(samples, y)]
        ax.set_xticks(range(len(groups)), [f"{g.replace('_', ' ')} (n={int((cd.group == g).sum())})" for g in groups],
                      fontsize=5)
        tilt_xlabels(ax)
        ax.set_xlim(-0.6, len(groups) - 0.4)
        ax.set_ylim(bottom=0)
        ax.tick_params(axis="x", length=0)
        ax.set_title(_italic(sym), fontsize=7)
        ax.set_ylabel(r"log$_2$(normalised count + 1)" if letter == "a" else "")
        _panel(ax, letter, -0.3)
    fig.subplots_adjust(left=0.07, right=0.99, top=0.85, bottom=0.18)
    _save(fig, out_dir, "figure5_marker_genes", pd.DataFrame(rows))


def fig6_heatmap(data, contrasts, labels, out_dir, n_per_contrast: int = 15, zlim: float = 2.5):
    """Figure 6: z-scored expression of the top genes of each contrast."""
    import matplotlib.pyplot as plt
    import pandas as pd

    vik, _, _ = _diverging()
    cd = data["coldata"].set_index("sample")
    order = cd.index      # coldata follows the sample sheet: grouped by group already
    genes: list[str] = []
    for ct in contrasts:
        top = data["de"][ct["name"]].query("significant").nsmallest(n_per_contrast, "padj")["gene_id"]
        genes += [g for g in top if g not in genes]
    sym = pd.concat(data["de"].values()).drop_duplicates("gene_id").set_index("gene_id")["gene_symbol"]
    v = data["vst"].loc[genes, order]
    z = v.sub(v.mean(axis=1), axis=0).div(v.std(axis=1), axis=0)
    # Row order: by the group where the gene is highest, then by strength.
    gmeans = pd.DataFrame({g: z[cd.index[cd.group == g]].mean(axis=1) for g in GROUP_COLOURS})
    z = z.loc[gmeans.assign(top=gmeans.idxmax(axis=1).map({g: i for i, g in enumerate(GROUP_COLOURS)}),
                            val=gmeans.max(axis=1)).sort_values(["top", "val"], ascending=[True, False]).index]

    # Layout in millimetres so margins stay the same whatever the number of genes:
    # legend + group strip on top, sample names below, a fixed height per gene row.
    top_mm, strip_mm, gap_mm, bottom_mm, row_mm = 12.0, 2.0, 1.0, 16.0, 3.0
    body_mm = max(row_mm * len(z), 30.0)
    h = top_mm + strip_mm + gap_mm + body_mm + bottom_mm
    fig = plt.figure(figsize=(183 * MM, h * MM))
    left, width = 0.16, 0.66
    ax = fig.add_axes([left, bottom_mm / h, width, body_mm / h])
    sax = fig.add_axes([left, (bottom_mm + body_mm + gap_mm) / h, width, strip_mm / h], sharex=ax)
    cax = fig.add_axes([0.86, (bottom_mm + body_mm * 0.3) / h, 0.012, body_mm * 0.4 / h])
    im = ax.imshow(z.clip(-zlim, zlim), cmap=vik, vmin=-zlim, vmax=zlim, aspect="auto", interpolation="nearest")
    ax.set_yticks(range(len(z)), [_italic(sym.get(g, g)) if sym.get(g, g) != g else g for g in z.index], fontsize=4.5)
    ax.set_xticks(range(len(order)), order, fontsize=4.5)
    tilt_xlabels(ax)
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    # Group strip: one coloured cell per sample, in its own thin axes above the heatmap.
    from matplotlib.colors import ListedColormap
    gidx = [list(GROUP_COLOURS).index(cd.loc[s, "group"]) for s in order]
    sax.imshow([gidx], cmap=ListedColormap(list(GROUP_COLOURS.values())), vmin=-0.5,
               vmax=len(GROUP_COLOURS) - 0.5, aspect="auto", interpolation="nearest")
    sax.axis("off")
    cb = fig.colorbar(im, cax=cax, ticks=[-zlim, 0, zlim])
    cb.set_label("Expression vs gene average\n(z-score; blue low, red high)", fontsize=5)
    cb.ax.tick_params(labelsize=5, width=0.4, length=2)
    cb.outline.set_linewidth(0.4)
    _group_legend(fig, labels, loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.0))
    src = z.reset_index().rename(columns={"index": "gene_id"})
    src.insert(1, "gene_symbol", src["gene_id"].map(sym))
    _save(fig, out_dir, "figure6_top_genes_heatmap", src)


def figS1_ma(data, contrasts, out_dir):
    """Figure S1: MA plots (mean expression vs fold change)."""
    import matplotlib.pyplot as plt

    _, down_c, up_c = _diverging()
    fig, axes = plt.subplots(1, len(contrasts), figsize=(183 * MM, 62 * MM), sharey=True, gridspec_kw={"wspace": 0.12})
    for ax, ct, letter in zip(axes, contrasts, "abc"):
        df = data["de"][ct["name"]].dropna(subset=["padj"])
        c = df["direction"].map({"up": up_c, "down": down_c, "ns": NS_GREY})
        ax.scatter(np.log10(df["baseMean"] + 1), df["log2FC_shrunk"], s=2, c=list(c), linewidths=0, rasterized=True)
        ax.axhline(0, color="#222222", linewidth=0.5)
        ax.set_title(ct["label"], fontsize=6)
        ax.set_xlabel(r"log$_{10}$(mean normalised count + 1)")
        _panel(ax, letter, -0.12 if letter == "a" else -0.05)
    axes[0].set_ylabel(r"log$_2$ fold change (shrunken)")
    fig.subplots_adjust(left=0.07, right=0.99, top=0.85, bottom=0.18)
    _save(fig, out_dir, "figureS1_ma_plots")


def figS2_dispersion(data, out_dir):
    """Figure S2: DESeq2 dispersion estimates (model check)."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    d = data["dispersion"].dropna()
    d = d[d["baseMean"] > 0]
    fig, ax = plt.subplots(figsize=(89 * MM, 70 * MM))
    x = d["baseMean"]
    # DESeq2 sets per-gene estimates it cannot measure to a floor of 1e-8; drawing them there would
    # stretch the axis, so values below FLOOR are drawn on the bottom edge as small triangles.
    floor = 1e-4
    low = d["gene_est"] < floor
    ax.scatter(x[~low], d.loc[~low, "gene_est"], s=1.5, color=NS_GREY, linewidths=0, rasterized=True)
    ax.scatter(x[low], np.full(int(low.sum()), floor), s=3, marker="v", color=NS_GREY, linewidths=0,
               rasterized=True, clip_on=False)
    ax.scatter(x, d["final"], s=1.5, color="#0072B2", linewidths=0, rasterized=True)
    srt = d.sort_values("baseMean")
    ax.plot(srt["baseMean"], srt["fitted"], color="#D55E00", linewidth=1)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(bottom=floor)
    ax.set_xlabel("Mean normalised count")
    ax.set_ylabel("Dispersion (plant-to-plant noise\nwithin a group)")
    handles = [Line2D([], [], marker="o", linestyle="", color=NS_GREY, markersize=3, label="Per gene"),
               Line2D([], [], marker="v", linestyle="", color=NS_GREY, markersize=3,
                      label=f"Per gene, below {floor:g} ({int(low.sum()):,} genes)"),
               Line2D([], [], color="#D55E00", linewidth=1, label="Fitted trend"),
               Line2D([], [], marker="o", linestyle="", color="#0072B2", markersize=3, label="Final (used in tests)")]
    ax.legend(handles=handles, frameon=False, fontsize=5, loc="upper right")
    fig.subplots_adjust(left=0.17, right=0.97, top=0.95, bottom=0.17)
    _save(fig, out_dir, "figureS2_dispersion")


def make_all(cfg: dict, qc_path: str | Path, deseq_dir: str | Path, out_dir: str | Path) -> None:
    """Draw every RNA-seq figure."""
    import matplotlib

    matplotlib.use("Agg")
    import pandas as pd

    _style()
    rna = cfg["rnaseq"]
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    labels = rna["group_labels"]
    data = load(deseq_dir, rna["contrasts"])
    qc = pd.read_csv(qc_path, sep="\t")

    fig2_read_qc(qc, labels, rna["min_pct_mapped"], out_dir)
    fig3_similarity(data, labels, out_dir)
    fig4_volcano(data, rna["contrasts"], rna["alpha"], rna["lfc_threshold"], rna["control_gene"], out_dir)
    fig5_markers(data, rna["marker_genes"], labels, rna["contrasts"], out_dir)
    fig6_heatmap(data, rna["contrasts"], labels, out_dir)
    figS1_ma(data, rna["contrasts"], out_dir)
    figS2_dispersion(data, out_dir)
    print("RNA-seq figures written to", out_dir)

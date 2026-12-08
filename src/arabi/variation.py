"""What drives the main axes of variation, and do the results survive correcting for it?

Two checks on the RNA-seq results:

A7  PC1 explained. The largest axis of variation between plants (PC1 of the PCA in
    Figure 3) is not the treatment. Each plant gets a score for a few gene sets with
    known biology (anthocyanin pigment, light harvesting, clock, senescence), and the
    scores are correlated with PC1, PC2 and the hidden factors from the sensitivity run.
A4  Sensitivity. ``workflow/scripts/sensitivity.R`` refits DESeq2 with 1..k hidden
    factors; this module summarises how many calls change.

Outputs: tables in ``results/rnaseq/variation/`` and Supplementary Figures S4 and S5.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from arabi.figure import MM, _italic, _style, tilt_xlabels
from arabi.rnaseq_figures import GROUP_COLOURS, GROUP_MARKERS, _diverging, _group_legend, _panel, _save, pca


def signature_scores(vst, signatures: dict):
    """Score per plant for each gene set: mean z-score of its genes.

    Genes missing from ``vst`` (not expressed enough to be tested) are skipped.
    Returns (scores: samples x sets, genes used per set).
    """
    import pandas as pd

    scores, used = {}, {}
    for name, ids in signatures.items():
        ids = [g for g in ids if g in vst.index]
        used[name] = ids
        if not ids:
            continue
        x = vst.loc[ids]
        z = x.sub(x.mean(axis=1), axis=0).div(x.std(axis=1).replace(0, np.nan), axis=0)
        scores[name] = z.mean(axis=0)
    return pd.DataFrame(scores), used


def eta_squared(values, labels) -> float:
    """Share of the variance in ``values`` explained by a categorical ``labels`` (0-1)."""
    v = np.asarray(values, dtype=float)
    lab = np.asarray(labels)
    total = ((v - v.mean()) ** 2).sum()
    between = sum(((v[lab == g].mean() - v.mean()) ** 2) * (lab == g).sum() for g in np.unique(lab))
    return float(between / total) if total else np.nan


def pc_drivers(vst, pcs, genes, n_top: int = 500, n: int = 20):
    """Genes most correlated with PC1 and PC2 (among the ``n_top`` most variable, as in the PCA)."""
    import pandas as pd

    x = vst.loc[vst.var(axis=1).sort_values().index[-n_top:]]
    rows = []
    for pc in ("PC1", "PC2"):
        r = x.T.corrwith(pcs.loc[x.columns, pc]).sort_values()
        for side, idx in (("negative", r.index[:n]), ("positive", r.index[::-1][:n])):
            for g in idx:
                rows.append({"pc": pc, "side": side, "gene_id": g,
                             "gene_symbol": genes.loc[g, "gene_symbol"] if g in genes.index else "",
                             "r": round(float(r[g]), 3)})
    return pd.DataFrame(rows)


def correlations(scores, axes):
    """Pearson r of every signature score with every axis (PC1, PC2, W1, ...)."""
    import pandas as pd

    return pd.DataFrame({a: [float(np.corrcoef(scores[s], axes[a])[0, 1]) for s in scores.columns]
                         for a in axes.columns}, index=scores.columns)


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------

def figS4_variation(pcs, var, scores, corr, labels, out_dir):
    """S4: PC1 against the two strongest signatures (a, b); signature-axis correlations (c)."""
    import matplotlib.pyplot as plt

    cmap, _, _ = _diverging()
    top = corr["PC1"].abs().sort_values(ascending=False).index[:2]
    fig = plt.figure(figsize=(183 * MM, 62 * MM))
    axes = [fig.add_axes([0.06 + i * 0.27, 0.30, 0.20, 0.56]) for i in range(2)]
    for ax, name, letter in zip(axes, top, "ab"):
        for g, col in GROUP_COLOURS.items():
            m = pcs["group"] == g
            ax.scatter(scores.loc[pcs.index[m], name], pcs.loc[m, "PC1"], s=12, marker=GROUP_MARKERS[g],
                       color=col, edgecolor="white", linewidth=0.3)
        ax.set_xlabel(f"{name} score\n(mean z-score)")
        ax.set_ylabel(f"PC1 ({var[0]:.0f}% of variation)")
        r = corr.loc[name, "PC1"]
        # Put the r label in the empty corner: top right for a falling trend, top left for a rising one.
        ax.text(0.97 if r < 0 else 0.03, 0.95, f"r = {r:.2f}", transform=ax.transAxes, va="top",
                ha="right" if r < 0 else "left", fontsize=6)
        _panel(ax, letter, x=-0.25)
    _group_legend(fig, labels, loc="lower left", bbox_to_anchor=(0.06, 0.0), ncol=3, fontsize=6)

    ax = fig.add_axes([0.72, 0.30, 0.17, 0.56])
    im = ax.imshow(corr.to_numpy(), cmap=cmap, vmin=-1, vmax=1, aspect="auto")
    ax.set_xticks(range(corr.shape[1]), corr.columns)
    ax.set_yticks(range(corr.shape[0]), corr.index)
    for i in range(corr.shape[0]):
        for j in range(corr.shape[1]):
            v = corr.iat[i, j]
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=5,
                    color="white" if abs(v) > 0.6 else "black")
    tilt_xlabels(ax)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    cax = fig.add_axes([0.905, 0.30, 0.01, 0.56])
    fig.colorbar(im, cax=cax).set_label("Correlation (r)")
    _panel(ax, "c", x=-0.95)
    src = scores.join(pcs[["group", "PC1", "PC2"]]).reset_index(names="sample")
    _save(fig, out_dir, "figureS4_main_variation", src)


def figS5_sensitivity(summary, key, names: dict, contrast_titles: dict, alpha: float, out_dir):
    """S5: genes called per model (a) and the key flowering genes across models (b)."""
    import matplotlib.pyplot as plt

    cmap, _, _ = _diverging()
    contrasts = list(dict.fromkeys(summary["contrast"]))
    ks = sorted(summary["hidden_factors"].unique())
    fig = plt.figure(figsize=(183 * MM, 70 * MM))

    # a: significant genes (plain test) per contrast and model; filled part = also called by the main model
    from matplotlib.patches import Patch

    ax = fig.add_axes([0.07, 0.30, 0.36, 0.50])
    w = 0.8 / len(ks)
    shades = ["#4D4D4D", "#808080", "#A6A6A6", "#CCCCCC"]
    for j, k in enumerate(ks):
        s = summary[summary["hidden_factors"] == k].set_index("contrast").loc[contrasts]
        x = np.arange(len(contrasts)) + (j - (len(ks) - 1) / 2) * w
        ax.bar(x, s["kept_from_main"], w * 0.92, color=shades[j % len(shades)],
               label=f"{k} hidden factor{'s' if k != 1 else ''}")
        ax.bar(x, s["new"], w * 0.92, bottom=s["kept_from_main"], color="white",
               edgecolor=shades[j % len(shades)], linewidth=0.6)
    ax.set_xticks(range(len(contrasts)), [contrast_titles.get(c, c) for c in contrasts])
    tilt_xlabels(ax)
    ax.set_ylabel(f"Genes changed (FDR < {alpha:g})")
    handles, _ = ax.get_legend_handles_labels()
    handles += [Patch(facecolor="#808080", label="filled: also found by the main model"),
                Patch(facecolor="white", edgecolor="#808080", label="open: found only with the factors")]
    ax.legend(handles=handles, frameon=False, fontsize=5, ncol=2, loc="lower left", bbox_to_anchor=(0, 1.02))
    ax.text(-0.16, 1.30, "a", transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom")

    # b: log2 fold change of each key gene per contrast and model; x = not significant
    genes = list(names)
    cols = [(c, k) for c in contrasts for k in ks]
    mat = np.full((len(genes), len(cols)), np.nan)
    ns = np.zeros_like(mat, dtype=bool)
    kk = key.set_index(["gene_id", "contrast", "model"])
    for i, g in enumerate(genes):
        for j, (c, k) in enumerate(cols):
            if (g, c, k) in kk.index:
                r = kk.loc[(g, c, k)]
                mat[i, j] = r["log2FC"]
                ns[i, j] = not (np.isfinite(r["padj_any_change"]) and r["padj_any_change"] < alpha)
    ax = fig.add_axes([0.55, 0.30, 0.36, 0.58])
    im = ax.imshow(mat, cmap=cmap, vmin=-6, vmax=6, aspect="auto")
    for i, j in zip(*np.where(ns)):
        ax.text(j, i, "×", ha="center", va="center", fontsize=6, color="#333333")
    ax.set_yticks(range(len(genes)), [_italic(names[g]) for g in genes])
    ax.set_xticks(range(len(cols)), [str(k) for _, k in cols])
    ax.set_xlabel("Hidden factors in the model")
    for b in range(1, len(contrasts)):
        ax.axvline(b * len(ks) - 0.5, color="white", linewidth=1.5)
    for b, c in enumerate(contrasts):
        ax.text((b + 0.5) * len(ks) - 0.5, -0.8, contrast_titles.get(c, c), ha="center", va="bottom", fontsize=5)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    cax = fig.add_axes([0.925, 0.30, 0.01, 0.58])
    fig.colorbar(im, cax=cax).set_label("log$_2$ fold change")
    _panel(ax, "b", x=-0.16)
    _save(fig, out_dir, "figureS5_sensitivity", summary)


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def make_all(cfg: dict, deseq_dir, sens_dir, out_dir, fig_dir) -> None:
    """Write the variation tables, the sensitivity report and Figures S4-S5."""
    import matplotlib

    matplotlib.use("Agg")
    import pandas as pd

    _style()
    rna = cfg["rnaseq"]
    deseq_dir, sens_dir, out_dir, fig_dir = map(Path, (deseq_dir, sens_dir, out_dir, fig_dir))
    out_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)

    vst = pd.read_csv(deseq_dir / "vst.tsv", sep="\t", index_col=0)
    coldata = pd.read_csv(deseq_dir / "coldata.tsv", sep="\t").set_index("sample")
    genes = pd.read_csv(deseq_dir.parent / "genes.tsv", sep="\t", index_col=0)
    factors = pd.read_csv(sens_dir / "factors.tsv", sep="\t", index_col=0)
    summary = pd.read_csv(sens_dir / "summary.tsv", sep="\t")
    key = pd.read_csv(sens_dir / "key_genes.tsv", sep="\t")

    pcs, var = pca(vst)
    pcs = pcs.set_index("sample")[["PC1", "PC2"]].join(coldata[["group", "block", "date"]])
    scores, used = signature_scores(vst, rna["signatures"])
    w_cols = [w for w in ("W1", "W2") if w in factors.columns]      # fewer if sensitivity.max_factors < 2
    axes = pcs[["PC1", "PC2"]].join(factors[w_cols])
    corr = correlations(scores.loc[axes.index], axes)

    scores.round(3).reset_index(names="sample").to_csv(out_dir / "signature_scores.tsv", sep="\t", index=False)
    corr.round(3).reset_index(names="signature").to_csv(out_dir / "correlations.tsv", sep="\t", index=False)
    pc_drivers(vst, pcs, genes).to_csv(out_dir / "pc_drivers.tsv", sep="\t", index=False)

    # Plain-language report: what PC1/PC2 follow, and how stable the calls are.
    lines = []
    for pc, v in zip(("PC1", "PC2"), var[:2]):
        design = ", ".join(f"{c} {100 * eta_squared(pcs[pc], pcs[c]):.0f}%" for c in ("group", "date", "block"))
        best = corr[pc].abs().sort_values(ascending=False).index[:2]
        sigs = "; ".join(f"{s} r = {corr.loc[s, pc]:.2f}" for s in best)
        lines.append(f"{pc} ({v:.0f}% of variation): share explained by group, day, block: {design}. "
                     f"Strongest gene sets: {sigs}.")
    if "W1" in axes:
        w1 = corr["W1"].abs().idxmax()
        lines.append(f"Hidden factor W1 vs PC1: r = {np.corrcoef(axes['W1'], axes['PC1'])[0, 1]:.2f}; "
                     f"strongest gene set: {w1} (r = {corr.loc[w1, 'W1']:.2f}).")
    for g, ids in used.items():
        missing = len(rna["signatures"][g]) - len(ids)
        if missing:
            lines.append(f"Note: {missing} gene(s) of '{g}' were not tested (too few reads) and were skipped.")
    alpha = rna["alpha"]
    lines += ["", f"Sensitivity (plain test, FDR < {alpha:g}):"]
    for r in summary.itertuples():
        lines.append(f"  {r.contrast:<22} {r.hidden_factors} factors: {r.sig_any_change:>4} genes "
                     f"(kept {r.kept_from_main}, lost {r.lost_from_main}, new {r.new}); "
                     f"fold-change agreement with main model rho = {r.lfc_spearman_vs_main:.2f}")
    names = rna["pathway_genes"]
    # Stable = present in every model (main + each hidden-factor run), significant in all, same direction in all.
    n_models = summary["hidden_factors"].nunique()
    stable = []
    for g, name in names.items():
        sub = key[(key["gene_id"] == g) & (key["contrast"] == rna["story"]["cold"])]
        if (len(sub) == n_models and (sub["padj_any_change"] < alpha).all()
                and np.sign(sub["log2FC"]).nunique() == 1):
            stable.append(name)
    lines.append(f"Flowering genes changed by cold in every model: {', '.join(stable) or 'none'}.")
    (out_dir / "report.txt").write_text("\n".join(lines) + "\n")

    titles = {c["name"]: c.get("short", c["name"].replace("_", " ")) for c in rna["contrasts"]}
    figS4_variation(pcs, var, scores.loc[pcs.index], corr, rna["group_labels"], fig_dir)
    figS5_sensitivity(summary, key, dict(names), titles, alpha, fig_dir)
    print("\n".join(lines))

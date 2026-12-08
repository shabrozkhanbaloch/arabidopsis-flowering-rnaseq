"""Publication-ready figure following Nature's artwork guidelines.

* Width 183 mm (Nature double column); sans-serif type, 5-7 pt; bold
  lower-case panel labels at 8 pt.
* Colour-blind-safe Okabe-Ito colours, one per compartment, validated for
  deuteranopia / protanopia / tritanopia separation. Every bar is also
  named on the x axis, so identity never depends on colour alone.
* Bars start at zero; no 3-D, no dual axes; thin 0.5 pt axes; no gridlines.
* Vector PDF/SVG with editable text (TrueType fonts embedded) plus 600 dpi
  PNG/TIFF; the plotted numbers are written to a source-data table.
"""

from __future__ import annotations

from pathlib import Path

# Okabe & Ito (2008) colour-universal-design palette.
COLOURS = {
    "nuclear": "#0072B2",        # blue
    "chloroplast": "#009E73",    # bluish green
    "mitochondrion": "#D55E00",  # vermillion
    "bacterium": "#CC79A7",      # reddish purple
}
LEGEND = {"nuclear": "Nuclear", "chloroplast": "Chloroplast (Pt)", "mitochondrion": "Mitochondrion (Mt)",
          "bacterium": "Bacterium"}
MM = 1 / 25.4


def _style():
    import matplotlib as mpl
    from matplotlib import font_manager

    # Font: Liberation Sans (same letter widths as Arial), shipped in src/arabi/fonts/ under the SIL Open Font
    # License. Using the bundled copy, never a system font, makes the figure files identical on every computer.
    fonts_dir = Path(__file__).parent / "fonts"
    family = "Liberation Sans"
    fm = font_manager.fontManager
    fm.ttflist = [f for f in fm.ttflist if f.name != family]       # drop any system copy (could be another version)
    for ttf in sorted(fonts_dir.glob("LiberationSans-*.ttf")):
        fm.addfont(str(ttf))
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": [family], "font.size": 6,
        "axes.labelsize": 7, "axes.titlesize": 7, "xtick.labelsize": 6, "ytick.labelsize": 6,
        "legend.fontsize": 6, "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.direction": "out", "ytick.direction": "out",
        "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "ps.fonttype": 42,
        "svg.fonttype": "none", "svg.hashsalt": "arabi", "savefig.dpi": 600, "figure.dpi": 150, "axes.edgecolor": "#222222",
        "text.color": "#222222", "axes.labelcolor": "#222222", "xtick.color": "#222222", "ytick.color": "#222222",
        # Use the same font for $\it{...}$ so species names can be italic inside the legend.
        "mathtext.fontset": "custom", "mathtext.rm": family, "mathtext.it": f"{family}:italic",
    })
    return family


# No creation date in PDF/SVG files and a fixed salt for SVG element ids (svg.hashsalt above), so the
# same data always gives byte-identical figure files and a rerun shows no spurious changes.
_NO_DATE = {"pdf": {"CreationDate": None}, "svg": {"Date": None}}


def save(fig, path: str | Path, **kw) -> None:
    """``fig.savefig`` without timestamps, so outputs are reproducible byte for byte."""
    ext = Path(path).suffix.lstrip(".").lower()
    fig.savefig(path, metadata=_NO_DATE.get(ext), **kw)


def _italic(text: str) -> str:
    """Matplotlib mathtext for italic text. Each word is set separately so the
    gap between words is a normal text space (mathtext spaces are too wide)."""
    # Escape characters that mean something in mathtext (gene symbols can contain them).
    for ch in ("\\", "_", "$", "%", "#", "&", "{", "}"):
        text = text.replace(ch, "\\" + ch)
    return " ".join(r"$\it{" + word + "}$" for word in text.split())


def tilt_xlabels(ax, angle: float = 45) -> None:
    """Tilt categorical x tick labels (sample, group or chromosome names).

    Anchored at the label's right end so each label ends exactly under its tick.
    Numeric axes are left horizontal: tilted numbers are harder to read.
    """
    for lab in ax.get_xticklabels():
        lab.set_rotation(angle)
        lab.set_horizontalalignment("right")
        lab.set_rotation_mode("anchor")


def _bars(ax, labels, values, compartments, fmt):
    x = range(len(labels))
    bars = ax.bar(x, values, width=0.68, color=[COLOURS[c] for c in compartments], edgecolor="white",
                  linewidth=0.5, zorder=2)
    ax.set_xticks(list(x), labels)
    tilt_xlabels(ax)
    ax.set_xlim(-0.6, len(labels) - 0.4)
    ymax = max(values) * 1.15
    ax.set_ylim(0, ymax)
    for bar, v in zip(bars, values):
        ax.text(bar.get_x() + bar.get_width() / 2, v + ymax * 0.012, fmt(v), ha="center", va="bottom", fontsize=5)
    ax.tick_params(axis="x", length=0)
    return bars


def make_figure(chrom_table, genes, bacterium, bacterium_short: str, out_prefix: str | Path,
                bacterium_name: str | None = None):
    """Draw Figure 1 (a: GC% per sequence incl. bacterium; b: protein-coding genes).

    Writes ``<prefix>.{pdf,svg,png,tiff}``, ``<prefix>_source_data.tsv`` (the
    plotted numbers) and ``<prefix>_legend.md`` (caption + plain explanation).
    Returns the font family that was used.
    """
    bacterium_name = bacterium_name or bacterium_short
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd
    from matplotlib.patches import Patch

    family = _style()
    out_prefix = Path(out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)

    a = chrom_table[["sequence", "compartment", "gc_pct"]].copy()
    a["label"] = a["sequence"].map(lambda s: f"Chr{s}" if s.isdigit() else s)
    b_row = pd.DataFrame([{"sequence": bacterium_short, "compartment": "bacterium",
                           "gc_pct": round(100 * bacterium["gc_bases"].sum() / bacterium["acgt"].sum(), 4),
                           "label": bacterium_short}])
    a = pd.concat([a, b_row], ignore_index=True)
    g = genes[genes["sequence"] != "Total"].copy()
    g["label"] = g["sequence"].map(lambda s: f"Chr{s}" if s.isdigit() else s)

    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(183 * MM, 62 * MM),
                                     gridspec_kw={"width_ratios": [8, 7], "wspace": 0.28})
    _bars(ax_a, a["label"], a["gc_pct"], a["compartment"], lambda v: f"{v:.1f}")
    ax_a.set_ylabel("GC content (%)")
    ax_a.set_ylim(0, 60)
    ax_a.set_yticks(range(0, 61, 10))
    ax_a.get_xticklabels()[-1].set_fontstyle("italic")

    _bars(ax_b, g["label"], g["protein_coding_genes"], g["compartment"], lambda v: f"{int(v):,}")
    ax_b.set_ylabel("Protein-coding genes")
    ax_b.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{int(v):,}"))

    for ax, letter in ((ax_a, "a"), (ax_b, "b")):
        ax.text(-0.14, 1.04, letter, transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom")

    # One shared legend for both panels; the species name is italic, as journals require.
    handles = [Patch(facecolor=COLOURS[k], edgecolor="none", label=LEGEND[k] if k != "bacterium"
                     else f"Bacterium ({_italic(bacterium_short)})") for k in COLOURS]
    fig.legend(handles=handles, loc="upper center", ncol=4, frameon=False, bbox_to_anchor=(0.5, 1.0),
               handlelength=1.0, handleheight=0.8, columnspacing=1.6)
    fig.subplots_adjust(left=0.07, right=0.99, bottom=0.11, top=0.84)

    for ext in ("pdf", "svg", "png"):
        save(fig, out_prefix.with_suffix(f".{ext}"))
    fig.savefig(out_prefix.with_suffix(".tiff"), pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)

    src = pd.concat([
        a.assign(panel="a", measure="gc_pct", value=a["gc_pct"])[["panel", "label", "compartment", "measure", "value"]],
        g.assign(panel="b", measure="protein_coding_genes", value=g["protein_coding_genes"])[
            ["panel", "label", "compartment", "measure", "value"]],
    ])
    src.to_csv(f"{out_prefix}_source_data.tsv", sep="\t", index=False)
    Path(f"{out_prefix}_legend.md").write_text(legend_text(a, g, bacterium_name, bacterium_short, out_prefix.name))
    return family


def _relative(value: float, reference: float, name: str, near: float = 1.0) -> str:
    """Plain comparison phrase, computed so the legend never contradicts the data."""
    d = value - reference
    if abs(d) < near:
        return f"is almost the same as {name}"
    return f"is {abs(d):.1f} points {'higher' if d > 0 else 'lower'} than {name}"


def legend_text(a, g, bacterium_name: str, bacterium_short: str, stem: str) -> str:
    """Journal-style legend plus a plain-language explanation, with numbers from the data.

    ``a`` holds panel-a rows (label, compartment, gc_pct); ``g`` panel-b rows
    (label, compartment, protein_coding_genes).
    """
    gc = dict(zip(a["label"], a["gc_pct"]))
    nuc = a[a["compartment"] == "nuclear"]["gc_pct"]
    genes = dict(zip(g["label"], g["protein_coding_genes"]))
    nuc_genes = g[g["compartment"] == "nuclear"]
    # Italicise the binomial (first two words) only; the strain name stays upright.
    words = bacterium_name.split()
    bacterium_md = f"*{' '.join(words[:2])}* {' '.join(words[2:])}".strip()
    top = nuc_genes.loc[nuc_genes["protein_coding_genes"].idxmax()]
    low = nuc_genes.loc[nuc_genes["protein_coding_genes"].idxmin()]
    return f"""# Figure 1 legend

**Figure 1 | GC content and protein-coding gene number across the *Arabidopsis thaliana* genome.**
**a**, GC content of the five nuclear chromosomes (Chr1-Chr5), the mitochondrial genome (Mt) and the
chloroplast genome (Pt) of *A. thaliana* (TAIR10, Ensembl Plants release 63), with {bacterium_md}
for comparison. GC content is (G+C)/(A+C+G+T) x 100; ambiguous bases (N) are excluded.
**b**, Number of protein-coding genes on each sequence (Ensembl biotype `protein_coding`).
Numbers above bars give exact values. Colours mark the cell compartment. Source data: `{stem}_source_data.tsv`.

## What the figure shows, in plain language

DNA is a long text written with four letters: A, C, G and T. A genome is the full text for one organism.
Plant cells keep DNA in three places: the nucleus (the main store, split into five chromosomes),
the mitochondria (which supply the cell with energy) and the chloroplasts (which capture sunlight).

**Panel a** asks: what share of the letters are G or C? This share, the "GC content", differs between
organisms and is a simple fingerprint of a genome. Each bar is one piece of DNA.

- The five blue nuclear chromosomes all sit at {nuc.min():.1f}-{nuc.max():.1f}%. About {100 - nuc.mean():.0f} of every 100 letters are A or T.
- The chloroplast DNA (green, {gc['Pt']:.1f}%) {_relative(gc['Pt'], nuc.mean(), 'the nucleus')}.
- The mitochondrial DNA (orange, {gc['Mt']:.1f}%) {_relative(gc['Mt'], nuc.mean(), 'the nucleus')}.
- The bacterium *{bacterium_short}* (pink, {gc[bacterium_short]:.1f}%) {_relative(gc[bacterium_short], max(nuc.max(), gc['Pt'], gc['Mt']), 'the highest plant bar')}.

**Panel b** asks: how many genes, the instructions for making proteins, sit on each piece of DNA?
Each nuclear chromosome carries thousands ({low['protein_coding_genes']:,} on {low['label']} to
{top['protein_coding_genes']:,} on {top['label']}). The mitochondrion ({genes['Mt']:,}) and the chloroplast
({genes['Pt']:,}) carry only about a hundred each, so their bars are barely visible. Both descend from
bacteria that once lived inside the cell, and they keep only a small set of their own genes.
"""

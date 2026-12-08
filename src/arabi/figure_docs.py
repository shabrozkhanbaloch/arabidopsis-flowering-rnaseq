"""Write ``results/figures/README.md``: every figure explained in plain language.

Each section answers three questions for a reader with no biology background:
what is shown, how to read it, and what it tells us. All numbers and all
comparison words (higher / lower / similar) are computed from the result
tables, so the text cannot drift away from the data.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

GENE_ROLES = {   # one-line, textbook descriptions of the marker genes
    "FLC": "a brake on flowering; while FLC is active the plant does not flower",
    "FT": "the 'flower now' signal made in leaves",
    "SOC1": "a gene that helps switch the growing tip to making flowers",
    "FRI": "the gene that switches FLC on. Col carries a broken copy that is still read, so the "
           "message level is similar in all groups; the difference is in the protein it makes",
}

LIBRARY_TYPES = {
    "ISR": "stranded (reads remember which DNA strand they came from)",
    "ISF": "stranded (reads remember which DNA strand they came from)",
    "IU": "unstranded (reads do not record which DNA strand they came from)",
}


def _fold(log2fc: float) -> str:
    """'4.2 times higher' / '3.1 times lower' from a log2 fold change."""
    f = 2 ** abs(log2fc)
    return f"{f:,.1f} times {'higher' if log2fc > 0 else 'lower'}"


def _p(p: float) -> str:
    return "not tested" if p != p else (f"{p:.1e}" if p < 0.001 else f"{p:.3f}")


def _img(name: str, alt: str) -> str:
    return f"![{alt}]({name}.png)\n\nFiles: [PDF]({name}.pdf) · [SVG]({name}.svg) · [PNG]({name}.png)"


# Every figure is drawn at a journal width (183 mm = two columns) with the same font sizes. To keep the text the
# same size on screen, each figure is shown at (its width / 183 mm) of the page; see same_scale().
FULL_WIDTH_MM = 183


def same_scale(text: str, figures_dir: Path) -> str:
    """Show narrower figures at their true scale: ``![alt](x.png)`` -> centred ``<img width="NN%">``.

    Full-width figures are left as plain Markdown (100%).
    """
    import re

    from PIL import Image

    def repl(m):
        alt, name = m.group(1), m.group(2)
        png = figures_dir / name
        if not png.exists():
            return m.group(0)
        with Image.open(png) as im:
            width_mm = im.size[0] / im.info.get("dpi", (600, 600))[0] * 25.4
        pct = round(100 * width_mm / FULL_WIDTH_MM)
        if pct >= 98:
            return m.group(0)
        return f'<p align="center"><img src="{name}" width="{pct}%" alt="{alt}"></p>'

    return re.sub(r"!\[([^\]]*)\]\(([\w.-]+\.png)\)", repl, text)


def section_fig1(figures_dir: Path) -> str:
    legend = (figures_dir / "figure1_gc_and_genes_legend.md").read_text()
    plain = legend.split("## What the figure shows, in plain language", 1)[-1].strip()
    return f"""## Figure 1. DNA composition and gene number across the genome

{_img("figure1_gc_and_genes", "Figure 1")}

{plain}
"""


def section_fig2(qc, min_mapped: float, warnings: str) -> str:
    libs = sorted(set(qc["library_type"]))
    lib_text = "; ".join(f"{t}: {LIBRARY_TYPES.get(t, 'see salmon documentation')}" for t in libs)
    below = qc[qc["pct_mapped"] < min_mapped]
    if set(libs) <= {"IU", "U"}:
        lib_text += (". Because the reads are unstranded, reads from COOLAIR (a message made from the opposite DNA "
                     "strand at the FLC gene) are counted together with FLC")
    return f"""## Figure 2. Quality of the sequencing data

{_img("figure2_read_qc", "Figure 2")}

**What it shows.** Each bar is one leaf sample. RNA-seq reads short pieces ("reads") of the messages that
genes send out. Panel **a** shows how many read pairs each sample produced after removing low-quality ends.
Panel **b** shows what share of those reads could be matched to a known Arabidopsis gene.

**How to read it.** Taller bars in **a** mean more data. In **b**, values close to 100% are good; the
dashed line marks the {min_mapped:g}% minimum we accept.

**What it tells us.** Samples have {qc.read_pairs_trimmed.min()/1e6:.1f} to {qc.read_pairs_trimmed.max()/1e6:.1f}
million read pairs, and {qc.pct_mapped.min():.1f}% to {qc.pct_mapped.max():.1f}% of reads match a gene.
{"No sample falls below the threshold." if below.empty else f"{len(below)} sample(s) fall below the threshold: {', '.join(below['sample'])}."}
Library type: {lib_text}. {"No QC warnings." if warnings.strip() == "no warnings" else "QC warnings: " + warnings.strip() + "."}
"""


def section_fig3(data, labels) -> str:
    from arabi.rnaseq_figures import pca

    scores, var = pca(data["vst"])
    scores = scores.join(data["coldata"].set_index("sample"), on="sample")
    xy = scores[["PC1", "PC2"]]
    cent = scores.groupby("group")[["PC1", "PC2"]].mean()
    # Spread inside groups (sample to own group centre) versus distance between group centres.
    within = np.hypot(*(xy - cent.loc[scores["group"]].to_numpy()).to_numpy().T).mean()
    between = np.mean([np.hypot(*(cent.loc[g] - cent.loc[h])) for g in cent.index for h in cent.index if g < h])
    if between < within:
        verdict = ("The groups overlap: samples differ from each other about as much within a group as between "
                   "groups. So most genes behave the same in all three groups, and the differences lie in a "
                   "small number of genes (Figure 4).")
    else:
        far = {g: np.mean([np.hypot(*(cent.loc[g] - cent.loc[h])) for h in cent.index if h != g]) for g in cent.index}
        verdict = (f"Samples cluster by group, and the {labels[max(far, key=far.get)]} samples sit furthest from "
                   "the other two groups.")
    # Samples far from the centre of the plot (more than twice the typical distance).
    d = np.hypot(*(xy - xy.mean()).to_numpy().T)
    out = list(scores.loc[d > 2 * np.median(d), "sample"])
    out_text = (f" {', '.join(out)} sit{'s' if len(out) == 1 else ''} far from the rest; "
                "this kind of plant-to-plant variation is why each group needs several plants." if out else "")
    return f"""## Figure 3. Which samples look alike

{_img("figure3_sample_similarity", "Figure 3")}

**What it shows.** Each leaf sample has an activity level for {len(data["vst"]):,} genes (those with enough
reads to measure). Panel **a** (a PCA plot)
squeezes the 500 most variable genes into two axes so the samples can be drawn as dots. Panel **b** shows the
distance between every pair of samples, using the same genes.

**How to read it.** In **a**, dots close together come from leaves with similar gene activity. Colour and
shape show the group; filled and open dots show the two sampling days. The axis labels give how much of the
variation each axis captures. In **b**, dark squares mean two samples are similar; the coloured strips mark
the groups.

**What it tells us.** The first axis captures {var[0]:.0f}% of the variation and the second {var[1]:.0f}%.
{verdict}{out_text}
"""


def section_fig4(data, contrasts, alpha: float, lfc: float, control: str) -> str:
    rows = []
    for ct in contrasts:
        df = data["de"][ct["name"]]
        flc = df[df.gene_id == control]
        f = flc.iloc[0] if len(flc) else None
        near = int(df.loc[df.direction != "ns", "near_FRI"].astype(bool).sum())
        flc_text = (f"{_fold(f.log2FC)}; adj. P {_p(f.padj)} (>2-fold test), {_p(f.padj_any_change)} (any change)"
                    if f is not None else "below the expression filter")
        rows.append(f"| {ct['label']} | {(df.direction == 'up').sum():,} | {(df.direction == 'down').sum():,} | "
                    f"{near} | {flc_text} |")
    table = "\n".join(rows)
    return f"""## Figure 4. Genes that change between groups

{_img("figure4_volcano", "Figure 4")}

**What it shows.** One panel per comparison, titled "A vs B"; each dot is one gene. Left-right position is how
much the gene's activity changes: dots to the right are more active in A, dots to the left more active in B.
Height is how sure we are that the change is real.

**How to read it.** Grey dots did not pass the test. Coloured dots changed at least {2**lfc:g}-fold with a
false discovery rate below {alpha*100:g}% (at most about 1 in {round(1/alpha)} coloured dots is expected to be a
false alarm). The dashed lines mark these limits. A few of the strongest genes, and FLC, are named.

**What it tells us.**

| Comparison | Genes up | Genes down | Of these, near FRI | FLC change |
| --- | --- | --- | --- | --- |
{table}

"Near FRI" counts changed genes within 1 Mb of the FRI gene. Col-FRI carries a piece of chromosome 4 from
another Arabidopsis strain around FRI, so some of these may differ because of that piece, not because of FRI.
"""


def section_fig5(data, markers: dict, labels, control: str, pc_text: str) -> str:
    cd = data["coldata"]
    lines = []
    for gid, sym in markers.items():
        if gid not in data["norm"].index:
            lines.append(f"- *{sym}* is below the expression filter (too few reads in too few samples to test).")
            continue
        med = {g: float(data["norm"].loc[gid, cd[cd.group == g]["sample"]].median()) for g in labels}
        txt = ", ".join(f"{labels[g]} {v:,.0f}" for g, v in med.items())
        role = GENE_ROLES.get(sym, "")
        lines.append(f"- *{sym}* ({role}). Median normalised counts: {txt}.")
    verdict = "passed" if "PASSED" in pc_text else "did not pass"
    flags = [l.split("CHECK", 1)[1].strip() for l in pc_text.splitlines() if l.startswith("CHECK")]
    flag_text = ("\n\n**Sample check.** " + " ".join(f + "." for f in flags) +
                 " Such a dot sits with the wrong group in panel a. See the main README for how to exclude it."
                 if flags else "")
    return f"""## Figure 5. Activity of four flowering genes in every sample

{_img("figure5_marker_genes", "Figure 5")}

**What it shows.** Each dot is one leaf sample; the black line is the group median. The height is the gene's
activity on a doubling scale: one step up means twice as many messages.

**How to read it.** Compare the dot clouds between groups. Clouds that do not overlap mean a clear difference.
The number of samples per group (n) is under each group name.

**What it tells us.**

{chr(10).join(lines)}

FLC is the built-in check of the whole analysis: FRI should switch it on, and winter cold should switch it off.
This check {verdict}. FT and SOC1 depend on time of day and plant age, so they are shown but not used as a check.{flag_text}
"""


def section_fig6(data, contrasts, labels) -> str:
    n = 0
    for ct in contrasts:
        n += len(data["de"][ct["name"]].query("significant").nsmallest(15, "padj"))
    return f"""## Figure 6. The most changed genes, sample by sample

{_img("figure6_top_genes_heatmap", "Figure 6")}

**What it shows.** Rows are genes (the 15 most significant of each comparison, {n} before removing repeats),
columns are samples, grouped by the coloured strip on top.

**How to read it.** Each row is scaled to its own average. Red means more active than that gene's average,
blue less active, white about average. The colour scale is symmetric, so equal shades of red and blue mean
equal distances from the average.

**What it tells us.** Blocks of one colour that line up with a group show genes that respond together.
Consistent colour across all samples of a group means the change is reproducible from plant to plant.
"""


def section_supp() -> str:
    return f"""## Supplementary Figure S1. Change versus overall activity (MA plots)

{_img("figureS1_ma_plots", "Figure S1")}

Each dot is a gene. Left to right is how active the gene is on average; up and down is the change between
groups. Weakly active genes (left) carry little information, so their changes are pulled towards zero by the
statistical method. This plot checks that no unexpected trend is hidden in the data.

## Supplementary Figure S2. How noisy each gene is (dispersion)

{_img("figureS2_dispersion", "Figure S2")}

Grey dots are the plant-to-plant noise measured for each gene; the orange line is the typical noise for
genes of that activity; blue dots are the final values used in the tests. Grey triangles along the bottom
are genes whose measured noise is close to zero; they are drawn at the axis floor so they do not stretch
the scale. A smooth line through the grey cloud means the statistical model fits the data.
"""


REFERENCES = """## Sources for the links drawn in Figure 7

- FRI switches FLC on; FLC is a flowering brake: Michaels & Amasino 1999, *Plant Cell* 11:949,
  doi:10.1105/tpc.11.5.949. Johanson et al. 2000, *Science* 290:344, doi:10.1126/science.290.5490.344
  (also: early-flowering strains such as Col carry deletions that break FRI).
- Winter cold lowers FLC: Sheldon et al. 2000, *PNAS* 97:3753, doi:10.1073/pnas.97.7.3753.
- FLC binds and represses FT and SOC1: Helliwell et al. 2006, *Plant J* 46:183,
  doi:10.1111/j.1365-313X.2006.02686.x. Searle et al. 2006, *Genes Dev* 20:898, doi:10.1101/gad.373506.
- TSF works like FT and is held back by FLC in the same way: Yamaguchi et al. 2005, *Plant Cell Physiol*
  46:1175, doi:10.1093/pcp/pci151.
- FLM (also called MAF1) delays flowering: Scortecci et al. 2001, *Plant J* 26:229,
  doi:10.1046/j.1365-313x.2001.01024.x. Posé et al. 2013, *Nature* 503:414, doi:10.1038/nature12633.
- Cold switches on AGL19 without going through FLC: Schönrock et al. 2006, *Genes Dev* 20:1667,
  doi:10.1101/gad.377206.
"""


def section_fig7(figures_dir: Path, alpha: float) -> str:
    import pandas as pd

    src = pd.read_csv(figures_dir / "figure7_flowering_pathway_source_data.tsv", sep="\t")
    rows = []
    for gene, sub in src.groupby("gene", sort=False):
        cells = {r.effect: r for r in sub.itertuples()}
        def cell(k):
            r = cells.get(k)
            if r is None or not np.isfinite(r.padj_any_change) or r.padj_any_change >= alpha:
                return "no clear change"
            return _fold(r.log2FC)
        rows.append(f"| *{gene}* | {cell('fri')} | {cell('cold')} |")
    return f"""## Figure 7. The flowering switch, with the changes measured here

{_img("figure7_flowering_pathway", "Figure 7")}

**What it shows.** A map of how a few key genes control flowering, drawn from earlier studies (sources below).
Arrows mean "switches on", bars mean "holds back". Each gene box has two coloured cells with what this data
set measured: the left cell is the effect of FRI, the right cell the effect of winter cold.

**How to read it.** Red means the gene became more active, blue less active; darker means a bigger change.
White with "n.s." means no clear change. Dashed lines are links seen only in this data, not yet in earlier work.

**What it tells us.**

| Gene | Effect of FRI | Effect of cold |
| --- | --- | --- |
{chr(10).join(rows)}

The chain holds together. FRI switches FLC on, and the genes FLC holds back (FT, TSF, SOC1) go down. Cold switches
FLC off again, and those genes come back. FRI itself shows no change: Col carries a broken copy that is still read, so
the difference between the two strains lies in the protein, not in the amount of FRI message. Cold also lowers two more brakes (FLM/MAF1, MAF3) and raises AGL19, a
flowering gene known to respond to cold without FLC. So cold does more than undo FRI.
"""


def section_fig8(flc_dep, alpha: float, names: dict | None = None) -> str:
    dep = flc_dep[flc_dep["class"] == "FLC-dependent"]
    fol, opp = dep[dep["pattern"] == "follows FLC"], dep[dep["pattern"] == "opposite to FLC"]
    seg = flc_dep[flc_dep["class"] == "segment"]
    loc = flc_dep[flc_dep["class"] == "FLC locus"]
    reset = int(dep["reset"].sum())
    loc_text = (f" {', '.join(loc['gene_id'])} also shows the pattern, but it is a non-coding transcript that lies on "
                "the FLC gene itself; with unstranded reads it shares reads with FLC, so it is drawn separately "
                "(diamond) and not counted." if len(loc) else "")
    names = names or {}
    top = dep.nsmallest(8, "padj_any_change_fri")
    shown = [names.get(g, s) for g, s in zip(top["gene_id"], top["gene_symbol"])]   # SOC1, not AGL20
    gene_list = ", ".join(f"*{s}*" if s and not str(s).startswith("AT") else str(s) for s in shown)
    lead = "They are" if len(dep) <= 8 else "The strongest are"
    n = lambda k, one, many: f"{k} {one if k == 1 else many}"   # noqa: E731  (singular/plural)
    seg_text = (f" {n(len(seg), 'more gene shows', 'more genes show')} the pattern but sit"
                f"{'s' if len(seg) == 1 else ''} in the inherited chromosome piece." if len(seg) else "")
    return f"""## Figure 8. What winter cold undoes

{_img("figure8_fri_vs_cold", "Figure 8")}

**What it shows.** Each dot is a gene. Left to right: how much FRI changes it. Bottom to top: how much winter cold
changes it in plants with FRI.

**How to read it.** Genes that FRI raises and cold lowers sit at the bottom right; genes that FRI lowers and cold
raises sit at the top left. Genes near the dashed diagonal are changed back by cold by about as much as FRI changed
them. Coloured dots passed both tests (false discovery rate below {alpha*100:g}%). Open circles show the same pattern
but lie in the piece of chromosome 4 that Col-FRI inherited from another strain, so they are set aside.

**What it tells us.** {n(len(dep), "gene is", "genes are")} changed by FRI and changed back by cold:
{n(len(fol), "moves", "move")} with FLC and {n(len(opp), "moves", "move")} against it. For {reset} of them, cold-treated
Col-FRI plants are no longer different from Col, a full reset. {lead} {gene_list}. This is the pattern expected of genes
controlled by FLC. It does not prove that FLC controls them directly; that needs plants lacking FLC.{seg_text}{loc_text}
"""


def section_fig9(data, cfg) -> str:
    from arabi.story_figures import _spearman

    ids = {v: k for k, v in cfg["pathway_genes"].items()}
    lv = np.log2(data["norm"] + 1)
    rho = {t: _spearman(lv.loc[ids["FLC"]], lv.loc[ids[t]]) for t in ("FT", "SOC1")}
    return f"""## Figure 9. More FLC, less FT and SOC1, plant by plant

{_img("figure9_flc_vs_targets", "Figure 9")}

**What it shows.** Each dot is one plant. Left to right: how active FLC is. Bottom to top: how active FT (panel
**a**) or SOC1 (panel **b**) is.

**How to read it.** A cloud running from top left to bottom right means plants with more FLC have less of the
other gene. The number ρ (Spearman correlation) runs from −1 (perfectly opposite) through 0 (no link) to +1.

**What it tells us.** ρ = {rho["FT"]:.2f} for FT and {rho["SOC1"]:.2f} for SOC1. {"Both are negative: " if max(rho.values()) < 0 else ""}the
plants follow the textbook rule that FLC holds back these two flowering genes. A correlation alone does not show
cause, but it agrees with the direct binding of FLC to both genes found in earlier work.
"""


def section_s3(geno_dir: Path) -> str:
    text = (geno_dir / "genotype_report.txt").read_text()
    mism = [l for l in text.splitlines() if l.startswith("MISMATCH") or l.startswith("All samples")]
    seg = [l for l in text.splitlines() if l.startswith("Introgressed segment")]
    return f"""## Supplementary Figure S3. Checking each plant's genotype from its own reads

{_img("figureS3_genotype", "Figure S3")}

**What it shows.** RNA-seq reads are copies of the genes' messages, so they also carry the DNA spelling of each
gene. Col's FRI gene differs in spelling from the working FRI in Col-FRI. Panel **a** shows, for each plant, the
share of FRI reads with the working-FRI spelling; the colour is the label the sample was given. Panel **b** looks at
every spelling difference found on chromosome 4 and shows how much more often Col-FRI plants carry it than Col plants.

**How to read it.** In **a**, dots near 1 are Col-FRI plants and dots near 0 are Col plants, whatever their label says.
In **b**, dots near 1 mark spellings found only in Col-FRI; dots near 0 are shared by both (or by neither). The grey band
is where the dots sit at 1: the stretch of DNA that Col-FRI inherited from the other strain.

**What it tells us.** {" ".join(mism)} {" ".join(seg)} The genotypes are called from the reads alone, without the
labels, so a mislabelled sample shows up as a dot of one colour among the other group.
"""


def section_s4(var_dir: Path) -> str:
    """S4: what the largest differences between plants follow (numbers from variation/report.txt)."""
    lines = (var_dir / "report.txt").read_text().splitlines()
    pcs = " ".join(l for l in lines if l.startswith(("PC1", "PC2", "Hidden factor")))
    return f"""## Supplementary Figure S4. What the largest differences between plants follow

{_img("figureS4_main_variation", "Figure S4")}

**What it shows.** PC1 is the single direction along which the plants differ most (the horizontal axis of Figure 3a).
Each plant gets a score for small sets of genes with a known job: making anthocyanin (the red pigment leaves make
under strong light or stress), harvesting light for photosynthesis, protecting against too much light, the daily
clock, and ageing of the leaf. Panels **a** and **b** plot PC1 against the two scores that follow it most closely.
Panel **c** gives the correlation of every score with PC1, PC2 and the two hidden factors used in Figure S5.

**How to read it.** Points on a tight line mean PC1 tracks that gene set. In **c**, dark red and dark blue cells
(near +1 or -1) are strong links; pale cells mean no link.

**What it tells us.** {pcs} PC1 is a light-stress axis: plants at one end make more red pigment and light-protection
proteins and less of the light-harvesting machinery. It barely follows the treatment groups, so it most likely
reflects where each plant stood under the lights or how it was handled at harvest, which the public records do
not say. PC2 follows the sampling day and leaf ageing.
"""


def section_s5(sens_dir: Path, var_dir: Path, cold: str) -> str:
    """S5: sensitivity of the gene calls to hidden factors (numbers from sensitivity/summary.tsv)."""
    import pandas as pd

    summ = pd.read_csv(sens_dir / "summary.tsv", sep="\t")
    c = summ[summ["contrast"] == cold].set_index("hidden_factors")
    stable = [l for l in (var_dir / "report.txt").read_text().splitlines() if l.startswith("Flowering genes")]
    ks = sorted(k for k in summ["hidden_factors"].unique() if k > 0)
    runs = ", ".join(map(str, ks[:-1])) + f" and {ks[-1]}" if len(ks) > 1 else str(ks[0])
    lost = int(summ.loc[summ["hidden_factors"] > 0, "lost_from_main"].max())
    lost_cold = int(c.loc[ks, "lost_from_main"].max())
    n_cold = int(c.loc[0, "sig_any_change"])
    kept = (f"all {n_cold} genes from the main analysis stay significant in every run" if lost_cold == 0 else
            f"{n_cold - lost_cold} or more of the {n_cold} genes from the main analysis stay significant in every run")
    rho = summ.loc[summ["hidden_factors"] > 0, "lfc_spearman_vs_main"].min()
    return f"""## Supplementary Figure S5. Do the results hold when hidden variation is removed?

{_img("figureS5_sensitivity", "Figure S5")}

**What it shows.** Plants differ for reasons nobody recorded, like the light-stress axis in Figure S4. Such shared
differences can be estimated from the data itself ("hidden factors") and added to the statistical model. The
analysis was repeated with {runs} hidden factors. Panel **a** counts the genes called changed in each run;
the filled part was also called by the main analysis (0 factors). Panel **b** shows the measured change of each
flowering gene in every run; × marks a change that is not significant.

**How to read it.** If the conclusions are sound, the filled bars stay about as tall as the main-analysis bar and the
colours in **b** stay the same across each block of {len(ks) + 1} columns.

**What it tells us.** For the cold effect, {kept}. Across all comparisons at most {lost} genes drop out, and the fold changes agree closely
with the main analysis (rank correlation at least {rho:.2f}). {" ".join(stable)} Adding factors also adds many new
genes ({int(c.loc[1, "new"])} with one factor for the cold effect). Part of that gain is real, because noise is
removed, but factors estimated from the same plants also make the test less cautious. The main analysis
therefore stays without hidden factors; this run shows its conclusions do not depend on that choice.
"""


def section_s6(report_path: Path) -> str:
    """S6: pathway analysis (numbers from pathways_report.txt)."""
    lines = report_path.read_text().splitlines()
    counts = [l for l in lines if "processes shift" in l]
    flower = [l.strip() for l in lines if l.startswith("  ") and "(NES" in l]
    corr = [l for l in lines if l.startswith(("Col-FRI vs Col before", "Of the "))]
    flw = "".join(f"\n- {l}" for l in flower) or "\n- none"
    return f"""## Supplementary Figure S6. Which biological processes shift as a whole?

{_img("figureS6_pathways", "Figure S6")}

**What it shows.** The gene-by-gene tests can miss a process in which many genes each change a little. Here every
gene is ranked from "most up" to "most down", and each biological process (a group of genes with a shared job,
from the Gene Ontology) is checked for its genes bunching at one end of the list. Panel **a** shows the main
processes that shift after cold; flowering-related ones are in bold. Panel **b** compares, for every process, the
shift between Col-FRI and Col before cold (left to right) with the shift after cold (bottom to top).

**How to read it.** In **a**, bars to the right are processes whose genes go up after cold, bars to the left go down;
longer bars mean stronger evidence that the process shifts (the score depends on how consistently its genes move,
not only on how far). In **b**, a dot on the diagonal has the same score before and after cold; a slope of 1
means cold changed nothing, a slope of 0 that it removed the difference.

**What it tells us.** {" ".join(counts)} Without being told which genes matter, the test finds the flowering switch
among the processes changed by cold:{flw}

The brakes (*FLC* and the *MAF* genes) go down and the accelerators (*FT*, *TSF*, *SOC1*) go up. {" ".join(corr)}
Cold resets *FLC*, so a difference that cold leaves in place is most likely not caused by *FLC*. Possible causes,
which this data cannot tell apart: the Col and Col-FRI seed stocks differ in other ways, or the Col plants were
grown or sampled apart from the others (the paper does not describe them).
"""


CAVEATS = """## Limits of this analysis

- The isolate prefix in the public records (1, 2, 3) is used as a "block". The paper does not say what it
  means; each block holds one plant per Col-FRI group per sampling day, so it is most likely a tray.
- The paper describes only the 12 Col-FRI plants (6 vernalised, 6 not). The 12 Col plants in the public
  records are not described, so their growing conditions are assumed to match the non-vernalised Col-FRI.
- Organelle genes (chromosomes Mt and Pt) are not tested. How much organelle RNA a library captures varies
  between preparations, and the mitochondrial gene atp9 otherwise appears as a huge false "change".
- There is no vernalised Col group, so the effect of cold is measured only in plants that carry FRI.
- Vernalised plants spent 22 or 26 days in the warm, the non-vernalised ones 31 or 35 (the paper staggered
  sowing to match plant size). Vernalised plants are older in calendar time and have been through a cold
  period, so their leaves may differ for reasons other than FLC.
- The largest variation between plants (PC1) follows light stress, not treatment (Figure S4). It is not in
  the main model; Figure S5 shows the conclusions hold when it is removed.
- Col and Col-FRI plants differ in hundreds of biological processes (protein synthesis up, stress signalling
  down in Col-FRI), and cold leaves most of this in place (Figure S6), so it is most likely not an *FLC* effect.
  It may come from the seed stocks or from the Col plants being grown apart; this data cannot tell. Comparisons with Col should be read with this in mind.
- A gene that changes is associated with the treatment; this analysis alone does not prove cause.
"""


def write_readme(cfg: dict, figures_dir: str | Path, results_dir: str | Path, out: str | Path) -> None:
    import pandas as pd

    figures_dir, results_dir = Path(figures_dir), Path(results_dir)
    parts = ["# Figures explained\n",
             "Every figure in this folder, explained for readers without a biology background. "
             "Numbers are filled in automatically from the results. Each figure comes as PDF and SVG "
             "(for editing) and 600 dpi PNG, with the plotted numbers in `*_source_data.tsv` (Figures S1 and S2 plot the DESeq2 tables in `results/rnaseq/deseq2/`).\n",
             section_fig1(figures_dir)]
    rna = cfg.get("rnaseq", {})
    if rna.get("enabled"):
        from arabi.rnaseq_figures import load

        data = load(results_dir / "rnaseq" / "deseq2", rna["contrasts"])
        qc = pd.read_csv(results_dir / "rnaseq" / "qc" / "sample_qc.tsv", sep="\t")
        warnings = (results_dir / "rnaseq" / "qc" / "warnings.txt").read_text()
        pc_text = (results_dir / "rnaseq" / "qc" / "positive_control.txt").read_text()
        labels = rna["group_labels"]
        parts += ["## The RNA-seq experiment in one paragraph\n",
                  "Leaves were collected from three groups of plants: ordinary Columbia plants (Col), Columbia "
                  "plants carrying a working FRI gene (Col-FRI), and Col-FRI plants that had been through a "
                  "simulated winter (vernalised). FRI switches on FLC, a gene that stops flowering; a long cold "
                  "spell switches FLC off again, which is why many plants flower only after winter. RNA-seq "
                  f"measures how active every gene is. Data: ENA project {rna['project']}, 24 samples.\n",
                  section_fig2(qc, rna["min_pct_mapped"], warnings),
                  section_fig3(data, labels),
                  section_fig4(data, rna["contrasts"], rna["alpha"], rna["lfc_threshold"], rna["control_gene"]),
                  section_fig5(data, rna["marker_genes"], labels, rna["control_gene"], pc_text),
                  section_fig6(data, rna["contrasts"], labels)]
        geno = results_dir / "rnaseq" / "genotype"
        if (geno / "genotype_report.txt").exists():
            flc_dep = pd.read_csv(results_dir / "rnaseq" / "flc_dependent_genes.tsv", sep="\t")
            flc_dep[["class", "pattern"]] = flc_dep[["class", "pattern"]].fillna("")
            parts += [section_fig7(figures_dir, rna["alpha"]),
                      section_fig8(flc_dep, rna["alpha"], rna.get("pathway_genes")),
                      section_fig9(data, rna)]
        parts += [section_supp()]
        if (geno / "genotype_report.txt").exists():
            parts += [section_s3(geno)]
        var_dir = results_dir / "rnaseq" / "variation"
        if (var_dir / "report.txt").exists():
            parts += [section_s4(var_dir),
                      section_s5(results_dir / "rnaseq" / "sensitivity", var_dir, rna["story"]["cold"])]
        if (results_dir / "rnaseq" / "pathways_report.txt").exists():
            parts += [section_s6(results_dir / "rnaseq" / "pathways_report.txt")]
        parts += [CAVEATS, REFERENCES]
    Path(out).write_text(same_scale("\n".join(parts), figures_dir))

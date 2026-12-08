"""Tests for the RNA-seq modules: sample sheet, tx2gene, QC, positive control,
and an end-to-end smoke test of the figures and the figures README on a
small synthetic data set (no downloads needed)."""

import json

import numpy as np
import pandas as pd
import pytest

from arabi import ena, rnaseq

# ---------------------------------------------------------------------------
# ena
# ---------------------------------------------------------------------------

BIOSAMPLE_XML = """<SAMPLE_SET><SAMPLE><SAMPLE_ATTRIBUTES>
<SAMPLE_ATTRIBUTE><TAG>treatment</TAG><VALUE>V</VALUE></SAMPLE_ATTRIBUTE>
<SAMPLE_ATTRIBUTE><TAG>genotype</TAG><VALUE>ColFRI</VALUE></SAMPLE_ATTRIBUTE>
<SAMPLE_ATTRIBUTE><TAG>isolate</TAG><VALUE>2_1D4</VALUE></SAMPLE_ATTRIBUTE>
<SAMPLE_ATTRIBUTE><TAG>collection_date</TAG><VALUE>2013-11-08</VALUE></SAMPLE_ATTRIBUTE>
</SAMPLE_ATTRIBUTES></SAMPLE></SAMPLE_SET>"""


def test_parse_biosample_xml():
    attrs = ena.parse_biosample_xml(BIOSAMPLE_XML)
    assert attrs["genotype"] == "ColFRI" and attrs["treatment"] == "V"


def test_assign_group_rejects_unknown():
    assert ena.assign_group("Col", "NV") == "Col_NV"
    with pytest.raises(ValueError):
        ena.assign_group("Ler", "V")


def test_build_rows_names_and_order():
    def run(acc, alias, sample):
        return {"run_accession": acc, "sample_accession": sample, "sample_alias": alias, "library_layout": "PAIRED",
                "read_count": "10", "fastq_ftp": f"ftp.x/{acc}_1.fq.gz;ftp.x/{acc}_2.fq.gz", "fastq_md5": "a;b"}

    runs = [run("R2", "T1_10", "S2"), run("R1", "T1_2", "S1")]
    attrs = {"S1": ena.parse_biosample_xml(BIOSAMPLE_XML), "S2": ena.parse_biosample_xml(BIOSAMPLE_XML)}
    rows = ena.build_rows(runs, attrs)
    # Sorted by the submitter's number (2 before 10), then named per group.
    assert [r["run"] for r in rows] == ["R1", "R2"]
    assert [r["sample"] for r in rows] == ["FRI_V_1", "FRI_V_2"]
    assert rows[0]["block"] == "B2" and rows[0]["fq1_url"] == "https://ftp.x/R1_1.fq.gz"


# ---------------------------------------------------------------------------
# rnaseq helpers
# ---------------------------------------------------------------------------

HEADER = (">AT5G10140.1 cdna chromosome:TAIR10:5:3173382:3179448:-1 gene:AT5G10140 "
          "gene_biotype:protein_coding transcript_biotype:protein_coding gene_symbol:FLC description:x y")


def test_parse_header():
    h = rnaseq.parse_header(HEADER)
    assert h == {"transcript_id": "AT5G10140.1", "gene_id": "AT5G10140", "gene_symbol": "FLC",
                 "gene_biotype": "protein_coding", "chromosome": "5", "start": 3173382, "end": 3179448}


def test_tx2gene_and_gene_table(tmp_path):
    fa = tmp_path / "t.fa"
    fa.write_text(HEADER + "\nACGT\n" + HEADER.replace("AT5G10140.1", "AT5G10140.2").replace("3179448", "3179999")
                  + "\nACGT\n")
    tx = rnaseq.tx2gene([fa])
    assert list(tx["transcript_id"]) == ["AT5G10140.1", "AT5G10140.2"]
    genes = rnaseq.gene_table(tx)
    assert genes.loc[0, "end"] == 3179999   # gene spans all its transcripts


def test_sample_qc(tmp_path):
    fastp = {"summary": {"before_filtering": {"total_reads": 2000},
                         "after_filtering": {"total_reads": 1800, "q30_rate": 0.95}}}
    (tmp_path / "s.json").write_text(json.dumps(fastp))
    sal = tmp_path / "s"
    (sal / "aux_info").mkdir(parents=True)
    (sal / "aux_info" / "meta_info.json").write_text(json.dumps(
        {"percent_mapped": 91.234, "num_processed": 900, "num_decoy_fragments": 9}))
    (sal / "lib_format_counts.json").write_text(json.dumps({"expected_format": "ISR",
                                                            "compatible_fragment_ratio": 0.99}))
    q = rnaseq.sample_qc("s", tmp_path / "s.json", sal)
    assert q["read_pairs_raw"] == 1000 and q["read_pairs_trimmed"] == 900
    assert q["pct_mapped"] == 91.23 and q["pct_decoy"] == 1.0 and q["library_type"] == "ISR"
    warn = rnaseq.qc_warnings(pd.DataFrame([q]), min_mapped=95)
    assert warn and "91.2%" in warn[0]


def _coldata():
    groups = ["Col_NV"] * 4 + ["FRI_NV"] * 3 + ["FRI_V"] * 3
    return pd.DataFrame({"sample": [f"s{i}" for i in range(10)], "group": groups,
                         "block": ["B1", "B2"] * 5, "date": ["d1"] * 5 + ["d2"] * 5, "size_factor": 1.0})


def test_positive_control_pass_and_fail():
    cd = _coldata()
    flc = [10] * 4 + [500] * 3 + [20] * 3
    norm = pd.DataFrame([flc], index=["FLC"], columns=cd["sample"])
    ok, text = rnaseq.positive_control(norm, cd, "FLC")
    assert ok and text.count("PASS") == 2
    norm.loc["FLC", ["s7", "s8", "s9"]] = 900   # cold no longer lowers FLC
    ok, text = rnaseq.positive_control(norm, cd, "FLC")
    assert not ok and "FAIL  vernalisation" in text


# ---------------------------------------------------------------------------
# Figures + README on synthetic DESeq2 output
# ---------------------------------------------------------------------------

CONTRASTS = [{"name": "FRI_effect", "test": "FRI_NV", "reference": "Col_NV", "label": "Col-FRI vs Col"},
             {"name": "vernalisation_effect", "test": "FRI_V", "reference": "FRI_NV", "label": "FRI V vs FRI NV"},
             {"name": "FRI_V_vs_Col", "test": "FRI_V", "reference": "Col_NV", "label": "FRI V vs Col"}]
MARKERS = {"AT5G10140": "FLC", "AT1G65480": "FT", "AT2G45660": "SOC1", "AT4G00650": "FRI"}


@pytest.fixture
def fake_results(tmp_path):
    """Write a small, deterministic set of files shaped like the workflow's outputs."""
    rng = np.random.default_rng(0)
    cd = _coldata()
    genes = list(MARKERS) + [f"G{i}" for i in range(200)]
    vst = pd.DataFrame(rng.normal(8, 1, (len(genes), len(cd))), index=genes, columns=cd["sample"])
    vst.loc[:, cd.group.values == "FRI_V"] += rng.normal(0, 2, (len(genes), 1))   # a group effect for the PCA
    norm = 2 ** vst
    d = tmp_path / "results" / "rnaseq" / "deseq2"
    d.mkdir(parents=True)
    vst.rename_axis("gene_id").to_csv(d / "vst.tsv", sep="\t")
    norm.loc["AT5G10140"] = [10] * 4 + [500] * 3 + [20] * 3
    norm.rename_axis("gene_id").to_csv(d / "normalized_counts.tsv", sep="\t")
    cd.to_csv(d / "coldata.tsv", sep="\t", index=False)
    pd.DataFrame({"gene_id": genes, "baseMean": norm.mean(axis=1).values, "gene_est": rng.uniform(0.01, 1, len(genes)),
                  "fitted": 0.1, "final": 0.1}).to_csv(d / "dispersion.tsv", sep="\t", index=False)
    for ct in CONTRASTS:
        lfc = rng.normal(0, 1.5, len(genes))
        lfc[0] = 3.0 if ct["name"] == "FRI_effect" else -3.0     # FLC behaves as expected
        padj = rng.uniform(0, 1, len(genes)) ** 4
        sig = (padj < 0.05) & (abs(lfc) > 1)
        pd.DataFrame({"gene_id": genes, "gene_symbol": [MARKERS.get(g, g) for g in genes],
                      "gene_biotype": "protein_coding", "chromosome": "1", "start": 1, "end": 2,
                      "near_FRI": [g == "AT4G00650" for g in genes], "baseMean": 100.0, "log2FC": lfc,
                      "lfcSE": 0.2, "log2FC_shrunk": lfc * 0.9, "pvalue": padj, "padj": padj,
                      "padj_any_change": padj, "significant": sig,
                      "direction": np.where(~sig, "ns", np.where(lfc > 0, "up", "down"))}
                     ).to_csv(d / f"{ct['name']}.tsv", sep="\t", index=False)
    pd.DataFrame({"contrast": [c["name"] for c in CONTRASTS]}).to_csv(d / "summary.tsv", sep="\t", index=False)
    qc_dir = tmp_path / "results" / "rnaseq" / "qc"
    qc_dir.mkdir()
    qc = cd[["sample", "group", "block", "date"]].assign(read_pairs_raw=8e6, read_pairs_trimmed=7.9e6, pct_q30=95.0,
                                                         pct_mapped=92.0, pct_decoy=1.0, library_type="ISR",
                                                         strand_compatible_ratio=0.99)
    qc.to_csv(qc_dir / "sample_qc.tsv", sep="\t", index=False)
    (qc_dir / "warnings.txt").write_text("no warnings\n")
    (qc_dir / "positive_control.txt").write_text("POSITIVE CONTROL PASSED\n")
    return tmp_path


def test_rnaseq_figures_and_readme(fake_results):
    from arabi import figure_docs, rnaseq_figures

    cfg = {"rnaseq": {"enabled": True, "project": "PRJ", "contrasts": CONTRASTS, "marker_genes": MARKERS,
                      "group_labels": {"Col_NV": "Col", "FRI_NV": "Col-FRI", "FRI_V": "Col-FRI vern."},
                      "min_pct_mapped": 80, "alpha": 0.05, "lfc_threshold": 1, "control_gene": "AT5G10140"}}
    figs = fake_results / "results" / "figures"
    rnaseq_figures.make_all(cfg, fake_results / "results/rnaseq/qc/sample_qc.tsv",
                            fake_results / "results/rnaseq/deseq2", figs)
    for name in ("figure2_read_qc", "figure3_sample_similarity", "figure4_volcano", "figure5_marker_genes",
                 "figure6_top_genes_heatmap", "figureS1_ma_plots", "figureS2_dispersion"):
        for ext in ("pdf", "svg", "png"):
            assert (figs / f"{name}.{ext}").stat().st_size > 0, name
    (figs / "figure1_gc_and_genes_legend.md").write_text("x\n## What the figure shows, in plain language\nPlain.\n")
    figure_docs.write_readme(cfg, figs, fake_results / "results", figs / "README.md")
    text = (figs / "README.md").read_text()
    assert text.count("**What it shows.**") >= 5
    assert "This check passed." in text
    # FLC's change in the summary table comes from the DE table (log2FC 3 -> 8 times higher).
    assert "| Col-FRI vs Col |" in text and "8.0 times higher" in text


def test_genotype_flags_finds_swapped_sample():
    """A Col sample with Col-FRI-like FLC is flagged; normal samples are not."""
    import pandas as pd
    from arabi.rnaseq import genotype_flags

    cd = pd.DataFrame({"sample": ["c1", "c2", "c3", "f1", "f2", "v1"],
                       "group": ["Col_NV"] * 3 + ["FRI_NV"] * 2 + ["FRI_V"]})
    norm = pd.DataFrame([[3, 4, 300, 290, 310, 5]], index=["FLC"], columns=cd["sample"])
    flags = genotype_flags(norm, cd, "FLC")
    assert len(flags) == 1 and "c3" in flags[0] and "Col-FRI" in flags[0]
    assert genotype_flags(norm, cd, "missing") == []


# ---------------------------------------------------------------------------
# Stage 3: genotype from reads, FLC-dependent genes, story figures
# ---------------------------------------------------------------------------

def _variant_table(tmp_path):
    """bcftools-query-shaped table: 4 Col, 3 Col-FRI; c3 is labelled Col but carries the FRI allele.

    Sites at 270 kb (inside FRI) and 0.1-1.4 Mb (segment) separate the genotypes;
    sites at 5 Mb are shared by all samples (reference differences, must be ignored).
    """
    samples = ["c1", "c2", "c3", "c4", "f1", "f2", "f3"]
    carries = {"c1": False, "c2": False, "c3": True, "c4": False, "f1": True, "f2": True, "f3": True}
    lines = ["# [1]POS\t[2]REF\t[3]ALT\t[4]QUAL\t" + "\t".join(f"[{i + 5}]{s}:AD" for i, s in enumerate(samples))]
    positions = [269_500, 270_200, 271_000] + list(range(100_000, 1_400_000, 50_000))
    for pos in positions:
        ad = ["0,10" if carries[s] else "10,0" for s in samples]
        lines.append(f"{pos}\tA\tG\t99\t" + "\t".join(ad))
    lines.append("5000000\tC\tT\t99\t" + "\t".join(["0,10"] * len(samples)))          # everyone differs from reference
    lines.append("270500\tACGTACGTACGTACGTA\tA\t80\t" + "\t".join(["0,8" if carries[s] else "8,0" for s in samples]))
    path = tmp_path / "variants.tsv.gz"
    import gzip
    with gzip.open(path, "wt") as fh:
        fh.write("\n".join(lines) + "\n")
    return path


def test_genotype_calls_and_segment(tmp_path):
    from arabi import genotype as gt

    sites, ref, alt = gt.read_variants(_variant_table(tmp_path))
    assert list(ref.columns) == ["c1", "c2", "c3", "c4", "f1", "f2", "f3"]
    assert (sites["kind"] == "indel").sum() == 1 and sites.loc[sites["kind"] == "indel", "indel_len"].iloc[0] == -16
    calls, fri_sites = gt.call_fri(sites, ref, alt, 268_901, 271_503)
    assert dict(zip(calls["sample"], calls["call"])) == {"c1": "Col", "c2": "Col", "c3": "Col-FRI", "c4": "Col",
                                                        "f1": "Col-FRI", "f2": "Col-FRI", "f3": "Col-FRI"}
    assert 5_000_000 not in set(fri_sites["pos"])
    markers = gt.marker_sites(sites, ref, alt, calls)
    assert not markers.loc[markers["pos"] == 5_000_000, "marker"].any()   # shared site is not a marker
    seg = gt.trace_segment(markers, 270_000)
    assert seg == (100_000, 1_350_000)
    labels = {"c1": "Col", "c2": "Col", "c3": "Col", "c4": "Col", "f1": "ColFRI", "f2": "ColFRI", "f3": "ColFRI"}
    text = gt.report(calls, labels, fri_sites, seg, markers, "FRI", "4")
    assert "MISMATCH: c3" in text and "1.25 Mb" in text


def test_flc_dependent_classes(fake_results, tmp_path):
    from arabi.rnaseq import flc_dependent

    d = fake_results / "results/rnaseq/deseq2"
    # Make G0 a clean FLC-like gene (up with FRI, down with cold, reset), G1 the same but in the segment.
    for name, lfc in (("FRI_effect", 2.0), ("vernalisation_effect", -2.0), ("FRI_V_vs_Col", 0.1)):
        df = pd.read_csv(d / f"{name}.tsv", sep="\t", dtype={"chromosome": str})
        for g in ("G0", "G1", "G2"):
            df.loc[df.gene_id == g, ["log2FC", "padj_any_change"]] = [lfc, 0.5 if name == "FRI_V_vs_Col" else 1e-6]
        df.loc[df.gene_id == "AT5G10140", ["chromosome", "start", "end"]] = ["5", 3_173_382, 3_179_448]
        df.loc[df.gene_id == "G1", ["chromosome", "start", "end"]] = ["4", 500_000, 501_000]
        df.loc[df.gene_id == "G2", ["chromosome", "start", "end"]] = ["5", 3_173_371, 3_179_600]   # on FLC
        df.to_csv(d / f"{name}.tsv", sep="\t", index=False)
    bed = tmp_path / "seg.bed"
    bed.write_text("4\t99999\t1350000\n")
    cfg = {"alpha": 0.05, "control_gene": "AT5G10140",
           "story": {"fri": "FRI_effect", "cold": "vernalisation_effect", "reset": "FRI_V_vs_Col"}}
    out = flc_dependent(d, cfg, bed).set_index("gene_id")
    assert out.loc["G0", "class"] == "FLC-dependent" and out.loc["G0", "pattern"] == "follows FLC"
    assert bool(out.loc["G0", "reset"])
    assert out.loc["G1", "class"] == "segment"
    assert out.loc["G2", "class"] == "FLC locus"
    bed.write_text("")                                   # no segment traced: fall back to the near_FRI flag
    assert flc_dependent(d, cfg, bed).set_index("gene_id").loc["G1", "class"] == "FLC-dependent"


def test_story_figures(fake_results, tmp_path):
    from arabi import genotype as gt
    from arabi import story_figures
    from arabi.rnaseq import flc_dependent

    pathway = {"AT4G00650": "FRI", "AT5G10140": "FLC", "AT1G77080": "FLM/MAF1", "AT5G65060": "MAF3",
               "AT1G65480": "FT", "AT4G20370": "TSF", "AT2G45660": "SOC1", "AT4G22950": "AGL19"}
    rna = {"contrasts": CONTRASTS, "alpha": 0.05, "fri_gene": "AT4G00650", "pathway_genes": pathway,
           "control_gene": "AT5G10140",
           "group_labels": {"Col_NV": "Col", "FRI_NV": "Col-FRI", "FRI_V": "Col-FRI vern."},
           "story": {"fri": "FRI_effect", "cold": "vernalisation_effect", "reset": "FRI_V_vs_Col"}}
    d = fake_results / "results/rnaseq/deseq2"
    geno = tmp_path / "geno"
    geno.mkdir()
    sites, ref, alt = gt.read_variants(_variant_table(tmp_path))
    calls, _ = gt.call_fri(sites, ref, alt, 268_901, 271_503)
    calls.insert(1, "label", ["Col", "Col", "Col", "Col", "ColFRI", "ColFRI", "ColFRI"])
    calls.to_csv(geno / "fri_genotype.tsv", sep="\t", index=False)
    gt.marker_sites(sites, ref, alt, calls).to_csv(geno / "marker_sites.tsv", sep="\t", index=False)
    (geno / "introgression.bed").write_text("4\t99999\t1350000\n")
    flc_dependent(d, rna, geno / "introgression.bed").to_csv(tmp_path / "flc.tsv", sep="\t", index=False)
    figs = tmp_path / "figs"
    figs.mkdir()
    story_figures.make_all({"rnaseq": rna}, d, tmp_path / "flc.tsv", geno, figs)
    for name in ("figure7_flowering_pathway", "figure8_fri_vs_cold", "figure9_flc_vs_targets", "figureS3_genotype"):
        for ext in ("pdf", "svg", "png"):
            assert (figs / f"{name}.{ext}").stat().st_size > 0, name


def test_diagram_restyle_handles_unknown_rules():
    """Rules without a caption must still give valid Graphviz labels (no empty <font> element)."""
    from arabi.diagram import restyle

    dot = 'digraph g {\n    0[label = "deseq2", color = "0.1 0.6 0.85"];\n' \
          '    1[label = "brand_new_rule", color = "0.2 0.6 0.85"];\n    0 -> 1\n}'
    out = restyle(dot)
    assert "<font point-size=\"8\"></font>" not in out
    assert "<<b>brand_new_rule</b>>" in out and "tximport + DESeq2" in out and "0 -> 1" in out


def test_signature_scores_and_eta_squared():
    """Gene-set score = mean z-score of the set's genes; missing genes are skipped."""
    import pandas as pd

    from arabi.variation import eta_squared, signature_scores

    vst = pd.DataFrame({"s1": [1.0, 2.0, 5.0], "s2": [3.0, 4.0, 5.0], "s3": [5.0, 6.0, 5.0]},
                       index=["A", "B", "C"])
    scores, used = signature_scores(vst, {"set": ["A", "B", "missing"]})
    assert used["set"] == ["A", "B"]
    assert scores["set"].round(6).tolist() == [-1.0, 0.0, 1.0]
    assert eta_squared([1, 1, 5, 5], ["a", "a", "b", "b"]) == 1.0
    assert eta_squared([1, 5, 1, 5], ["a", "a", "b", "b"]) == 0.0


def test_diagram_drops_all_and_redundant_arrows():
    """The 'all' rule is hidden and a -> c is dropped when a -> b -> c exists."""
    from arabi.diagram import restyle, transitive_reduction

    assert transitive_reduction({("a", "b"), ("b", "c"), ("a", "c")}) == {("a", "b"), ("b", "c")}
    dot = ('digraph g {\n    0[label = "download", color = "x"];\n    1[label = "decompress", color = "x"];\n'
           '    2[label = "faidx", color = "x"];\n    3[label = "all", color = "x"];\n'
           '    0 -> 1\n    1 -> 2\n    0 -> 2\n    2 -> 3\n}')
    out = restyle(dot)
    assert "0 -> 1" in out and "1 -> 2" in out and "0 -> 2" not in out
    assert "all" not in out and "cluster_data" in out and "cluster_genome" in out


def test_pathway_top_terms_and_flowering_flag():
    """Only main, significant terms are listed, split by direction and sorted by adjusted P."""
    import pandas as pd

    from arabi.pathways import is_flowering, top_terms

    df = pd.DataFrame({"go_id": ["GO:5", "GO:4", "GO:3", "GO:2", "GO:1", "GO:6"],
                       "term": ["a", "b", "c", "d", "e", "f"], "NES": [2.0, 1.5, -2.0, -1.0, 3.0, 1.2],
                       "pval": [0.002, 0.0001, 0.003, 0.4, 0.004, 0.001],
                       "padj": [0.01, 0.001, 0.02, 0.5, 0.03, 0.01],
                       "main": [True, True, True, True, False, True]})
    up, down = top_terms(df, alpha=0.05)
    assert list(up["term"]) == ["b", "f", "a"]     # e is not a main term; padj tie a/f broken by raw P
    assert list(down["term"]) == ["c"]             # d is not significant
    assert is_flowering("positive regulation of flower development")
    assert is_flowering("negative regulation of reproductive process")
    assert not is_flowering("translation")


def test_fri_reset_comparison_and_wording():
    """r and slope of the vernalised-vs-Col scores on the FRI scores; the conclusion follows the numbers."""
    import pandas as pd

    from arabi.pathways import compare_fri_reset, reset_sentence

    ids = [f"GO:{i}" for i in range(5)]
    fri = pd.DataFrame({"go_id": ids, "term": list("abcde"), "NES": [-2.0, -1.0, 0.0, 1.0, 2.0], "padj": 0.01})
    same = fri.assign(NES=fri["NES"]).drop(columns="term")             # cold changed nothing
    gone = fri.assign(NES=[0.1, -0.1, 0.0, 0.1, -0.1]).drop(columns="term")   # cold removed the difference
    _, r, slope = compare_fri_reset({"f": fri, "v": same}, "f", "v")
    assert abs(r - 1) < 1e-9 and abs(slope - 1) < 1e-9
    assert "remains after cold" in reset_sentence(r, slope)
    _, r, slope = compare_fri_reset({"f": fri, "v": gone}, "f", "v")
    assert abs(slope) < 0.1
    assert "removes most" in reset_sentence(r, slope)


def test_same_scale_shows_narrow_figures_at_true_width(tmp_path):
    """A 91.5 mm figure is shown at 50% of the page; a full 183 mm figure stays plain Markdown."""
    from PIL import Image

    from arabi.figure_docs import same_scale

    dpi = 600
    for name, mm in (("narrow.png", 91.5), ("wide.png", 183)):
        Image.new("RGB", (round(mm / 25.4 * dpi), 10)).save(tmp_path / name, dpi=(dpi, dpi))
    out = same_scale("![N](narrow.png)\n![W](wide.png)", tmp_path)
    assert '<img src="narrow.png" width="50%" alt="N">' in out
    assert "![W](wide.png)" in out

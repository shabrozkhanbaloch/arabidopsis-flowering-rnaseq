"""Tests for arabi.compare (pooled GC%, sentence logic) and a smoke test of arabi.figure."""

from pathlib import Path

import pandas as pd

from arabi.compare import compartment_table, three_sentences
from arabi.figure import make_figure


def _plant():
    # Two nuclear chromosomes of different size: pooled GC% must weight by size.
    return pd.DataFrame({
        "sequence": ["1", "2", "Mt", "Pt"],
        "compartment": ["nuclear", "nuclear", "mitochondrion", "chloroplast"],
        "length_bp": [3000, 1000, 400, 150],
        "gc_bases": [900, 500, 180, 54],
        "acgt": [3000, 1000, 400, 150],
        "gc_pct": [30.0, 50.0, 45.0, 36.0],
    })


def _bact():
    return pd.DataFrame({"sequence": ["NC"], "compartment": ["bacterium"], "length_bp": [5000],
                         "gc_bases": [2550], "acgt": [5000], "gc_pct": [51.0]})


def test_pooled_gc_is_weighted():
    comp = compartment_table(_plant(), _bact(), "E. coli")
    nuclear = comp.set_index("compartment").loc["nuclear"]
    # (900 + 500) / (3000 + 1000) = 35.0, not the mean of 30 and 50.
    assert nuclear["gc_pct"] == 35.0
    assert list(comp["compartment"]) == ["nuclear", "chloroplast", "mitochondrion", "bacterium"]


def test_sentences_follow_the_numbers():
    s1, s2, s3 = three_sentences(compartment_table(_plant(), _bact(), "E. coli"), "E. coli")
    assert "35.0% GC" in s1 and "16.0 points below E. coli" in s1
    assert "mitochondrial DNA (45.0%) is 10.0 points above" in s2
    assert s3.startswith("All three plant genomes are more AT-rich") and "mitochondrial genome comes closest" in s3


def test_small_differences_read_as_about_the_same():
    plant = _plant()
    plant.loc[plant["sequence"] == "Pt", "gc_bases"] = 53  # 35.3% vs nuclear 35.0%
    _, s2, _ = three_sentences(compartment_table(plant, _bact(), "E. coli"), "E. coli")
    assert "is about the same as the nuclear value" in s2


def test_figure_writes_all_formats(tmp_path):
    genes = pd.DataFrame({"sequence": ["1", "2", "Mt", "Pt", "Total"],
                          "compartment": ["nuclear", "nuclear", "mitochondrion", "chloroplast", "all"],
                          "protein_coding_genes": [10, 5, 2, 3, 20]})
    make_figure(_plant(), genes, _bact(), "E. coli", tmp_path / "fig")
    for ext in ("pdf", "svg", "png", "tiff"):
        assert (tmp_path / f"fig.{ext}").stat().st_size > 0
    src = pd.read_csv(tmp_path / "fig_source_data.tsv", sep="\t")
    assert set(src["panel"]) == {"a", "b"}


def test_figures_use_the_bundled_font():
    """Figures always use the Liberation Sans files shipped in src/arabi/fonts/, never a system copy."""
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import font_manager

    from arabi.figure import _style

    _style()
    fonts_dir = (Path(__file__).parents[1] / "src" / "arabi" / "fonts").resolve()
    for style in ("normal", "italic"):
        for weight in ("normal", "bold"):
            prop = font_manager.FontProperties(family="Liberation Sans", style=style, weight=weight)
            assert Path(font_manager.findfont(prop, fallback_to_default=False)).resolve().parent == fonts_dir

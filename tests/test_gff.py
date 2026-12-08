"""Tests for arabi.gff, arabi.gene_counts and arabi.transcript."""

from arabi.gene_counts import count_genes, counts_table
from arabi.gff import iter_features, parse_attributes, strip_prefix
from arabi.transcript import gene_transcripts


def test_attribute_unescaping():
    attrs = parse_attributes("ID=gene:G2;note=fake%3Bbiotype=protein_coding")
    assert attrs["note"] == "fake;biotype=protein_coding"
    assert "biotype" not in attrs


def test_type_filter(mini_gff):
    assert sum(1 for _ in iter_features(mini_gff, types={"gene"})) == 3


def test_protein_coding_counts_ignore_escaped_text(mini_gff):
    # G2 would be counted by `grep biotype=protein_coding`; our parser does not.
    assert count_genes(mini_gff) == {"chrA": 1, "chrB": 1}


def test_counts_table_keeps_zero_rows_and_total(mini_gff):
    df = counts_table(mini_gff, order=["chrA", "chrB", "chrC"])
    assert list(df["sequence"]) == ["chrA", "chrB", "chrC", "Total"]
    assert list(df["protein_coding_genes"]) == [1, 1, 0, 2]


def test_first_transcript_rule(mini_gff):
    txs = gene_transcripts(mini_gff, "G1")
    # G1.1 wins although G1.2 appears first in the file.
    assert [t.id for t in txs] == ["G1.1", "G1.2"]
    first = txs[0]
    assert len(first.exons) == 3
    # Exons come back in rank order, not file order.
    assert [e.start for e in first.exons] == [1, 4, 9]


def test_minus_strand_exon_order_without_rank(mini_gff):
    (tx,) = gene_transcripts(mini_gff, "G3")
    assert [e.start for e in tx.exons] == [5, 1]


def test_strip_prefix():
    assert strip_prefix("gene:AT5G10140") == "AT5G10140"
    assert strip_prefix("AT5G10140") == "AT5G10140"

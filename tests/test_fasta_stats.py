"""Tests for arabi.fasta_stats: lengths, base counts and the GC% definition."""

import math

from arabi.fasta_stats import SeqStats, iter_stats, stats_table


def test_counts_and_gc(mini_fa):
    a, b = list(iter_stats(mini_fa))
    # Header words after the first are ignored.
    assert a.sequence == "chrA" and b.sequence == "chrB"
    # Lower-case (soft-masked) bases are counted like upper-case ones.
    assert (a.length_bp, a.a, a.c, a.g, a.t, a.n) == (10, 2, 2, 2, 2, 2)
    # N is excluded from the GC% denominator.
    assert a.gc_pct == 50.0
    assert b.gc_pct == 75.0


def test_empty_sequence_gives_nan():
    assert math.isnan(SeqStats("empty").gc_pct)


def test_table_assigns_compartments(mini_fa):
    df = stats_table(mini_fa, {"chrA": "nuclear"}, default="other")
    assert list(df["compartment"]) == ["nuclear", "other"]
    assert list(df["length_bp"]) == [10, 8]

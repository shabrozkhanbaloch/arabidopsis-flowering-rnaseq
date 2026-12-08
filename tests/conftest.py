"""Shared test fixtures: paths to the tiny hand-made example files.

Expected answers, worked out by hand:

mini.fa
  chrA  ACGTacgtNN  length 10, A=C=G=T=2, N=2 -> GC% = 4/8 = 50.0 (N excluded)
  chrB  GGGCCCAT    length 8,  G=C=3, A=T=1 -> GC% = 6/8 = 75.0

mini.gff3
  protein-coding genes: chrA 1 (G1), chrB 1 (G3). G2 is ncRNA but hides the
  text "biotype=protein_coding" in an escaped attribute, so a plain grep
  would wrongly count it.
  G1 transcripts: G1.2 is listed first in the file, but G1.1 is the "first"
  transcript (lowest isoform number) and has 3 exons, listed out of order.
  G3.1 is on the minus strand with no rank attribute: exon 1 is 5-8.
"""

from pathlib import Path

import pytest

DATA = Path(__file__).parent / "data"


@pytest.fixture
def mini_fa() -> Path:
    return DATA / "mini.fa"


@pytest.fixture
def mini_gff() -> Path:
    return DATA / "mini.gff3"

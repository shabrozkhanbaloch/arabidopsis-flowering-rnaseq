"""Per-sequence statistics from a FASTA file: length, GC%, and ambiguous bases.

GC% is defined as (G + C) / (A + C + G + T) x 100, i.e. ambiguous bases such
as ``N`` are *excluded* from the denominator, so gaps in an assembly do not
dilute the value. The number of N / other bases is reported alongside so the
reader can see how much was excluded.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Iterator

from arabi.seqio import open_text


@dataclass
class SeqStats:
    sequence: str
    length_bp: int = 0
    a: int = 0
    c: int = 0
    g: int = 0
    t: int = 0
    n: int = 0

    @property
    def acgt(self) -> int:
        return self.a + self.c + self.g + self.t

    @property
    def gc_bases(self) -> int:
        return self.g + self.c

    @property
    def other(self) -> int:
        """Non-ACGT, non-N symbols (IUPAC codes such as R, Y, K...)."""
        return self.length_bp - self.acgt - self.n

    @property
    def gc_pct(self) -> float:
        return 100.0 * self.gc_bases / self.acgt if self.acgt else float("nan")

    def add(self, line: str) -> None:
        s = line.upper()
        self.length_bp += len(s)
        self.a += s.count("A")
        self.c += s.count("C")
        self.g += s.count("G")
        self.t += s.count("T")
        self.n += s.count("N")

    def as_row(self) -> dict:
        row = asdict(self)
        row.update(acgt=self.acgt, gc_bases=self.gc_bases, other=self.other, gc_pct=round(self.gc_pct, 4))
        return row


def iter_stats(path: str | Path) -> Iterator[SeqStats]:
    """Yield one :class:`SeqStats` per FASTA record (ID = first word of the header)."""
    current: SeqStats | None = None
    with open_text(path) as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current is not None:
                    yield current
                current = SeqStats(sequence=line[1:].split()[0])
            elif current is None:
                raise ValueError(f"{path}: sequence data before the first '>' header")
            else:
                current.add(line)
    if current is not None:
        yield current


COLUMNS = ["sequence", "compartment", "length_bp", "gc_pct", "gc_bases", "acgt", "n", "other"]


def stats_table(path: str | Path, compartments: dict[str, str] | None = None, default: str = "unknown"):
    """Return a pandas DataFrame with one row per sequence."""
    import pandas as pd

    rows = []
    for st in iter_stats(path):
        row = st.as_row()
        row["compartment"] = (compartments or {}).get(st.sequence, default)
        rows.append(row)
    return pd.DataFrame(rows, columns=COLUMNS)

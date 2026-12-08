"""Count genes of a given biotype (default: protein-coding) per chromosome."""

from __future__ import annotations

from collections import Counter
from pathlib import Path

from arabi.gff import iter_features


def count_genes(path: str | Path, biotype: str = "protein_coding") -> Counter:
    """Return ``Counter({seqid: n_genes})`` for ``gene`` features whose
    ``biotype`` attribute equals ``biotype`` (exact match on column 9, not a
    free-text grep)."""
    counts: Counter = Counter()
    for feat in iter_features(path, types={"gene"}):
        if feat.attributes.get("biotype") == biotype:
            counts[feat.seqid] += 1
    return counts


def counts_table(path: str | Path, order: list[str] | None = None, compartments: dict[str, str] | None = None,
                 biotype: str = "protein_coding"):
    """DataFrame of counts in ``order`` (sequences with zero genes are kept)."""
    import pandas as pd

    counts = count_genes(path, biotype)
    seqids = list(order or []) + sorted(s for s in counts if s not in (order or []))
    rows = [
        {"sequence": s, "compartment": (compartments or {}).get(s, "unknown"), f"{biotype}_genes": counts.get(s, 0)}
        for s in seqids
    ]
    df = pd.DataFrame(rows)
    total = {"sequence": "Total", "compartment": "all", f"{biotype}_genes": int(df[f"{biotype}_genes"].sum())}
    return pd.concat([df, pd.DataFrame([total])], ignore_index=True)

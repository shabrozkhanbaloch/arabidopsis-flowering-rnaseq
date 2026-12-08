"""A small, dependency-free, streaming GFF3 parser.

Only what this project needs: the nine columns, with column 9 parsed into a
dictionary and URL-escapes (e.g. ``%3B``) decoded, as the GFF3 spec requires.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Iterator
from urllib.parse import unquote

from arabi.seqio import open_text


@dataclass
class Feature:
    seqid: str
    source: str
    type: str
    start: int
    end: int
    score: str
    strand: str
    phase: str
    attributes: dict[str, str] = field(default_factory=dict)

    @property
    def id(self) -> str | None:
        return self.attributes.get("ID")

    @property
    def parents(self) -> list[str]:
        value = self.attributes.get("Parent")
        return value.split(",") if value else []

    @property
    def length(self) -> int:
        return self.end - self.start + 1


def parse_attributes(text: str) -> dict[str, str]:
    """Parse GFF3 column 9 (``key=value;key=value``) into a dict."""
    attrs: dict[str, str] = {}
    for part in text.strip().split(";"):
        if not part:
            continue
        key, sep, value = part.partition("=")
        if not sep:
            continue
        attrs[unquote(key.strip())] = ",".join(unquote(v) for v in value.split(","))
    return attrs


def iter_features(path: str | Path, types: Iterable[str] | None = None) -> Iterator[Feature]:
    """Yield features from a GFF3 file, optionally only of the given ``types``."""
    wanted = set(types) if types is not None else None
    with open_text(path) as fh:
        for lineno, line in enumerate(fh, start=1):
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) != 9:
                raise ValueError(f"{path}:{lineno}: expected 9 tab-separated columns, got {len(cols)}")
            if wanted is not None and cols[2] not in wanted:
                continue
            yield Feature(
                seqid=cols[0],
                source=cols[1],
                type=cols[2],
                start=int(cols[3]),
                end=int(cols[4]),
                score=cols[5],
                strand=cols[6],
                phase=cols[7],
                attributes=parse_attributes(cols[8]),
            )


def strip_prefix(identifier: str) -> str:
    """Ensembl IDs carry a type prefix (``gene:AT5G10140``); return the bare ID."""
    return identifier.split(":", 1)[1] if ":" in identifier else identifier

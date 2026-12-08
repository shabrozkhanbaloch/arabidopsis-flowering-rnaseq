"""Find a gene's transcripts and the exons of its first transcript.

"First transcript" rule (stated explicitly so the answer is reproducible):
the transcript whose isoform number is lowest (``AT5G10140.1`` before
``AT5G10140.2``); ties or non-numbered IDs fall back to file order.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from arabi.gff import Feature, iter_features, strip_prefix


@dataclass
class Transcript:
    id: str
    type: str
    seqid: str
    start: int
    end: int
    strand: str
    file_order: int
    exons: list[Feature] = field(default_factory=list)

    @property
    def isoform(self) -> float:
        suffix = self.id.rsplit(".", 1)[-1]
        return float(suffix) if suffix.isdigit() else float("inf")


def gene_transcripts(path: str | Path, gene_id: str) -> list[Transcript]:
    """All transcripts of ``gene_id`` (bare ID, e.g. ``AT5G10140``) with their exons,
    sorted by the first-transcript rule. Raises ``LookupError`` if none are found."""
    transcripts: dict[str, Transcript] = {}
    exons: list[Feature] = []
    for feat in iter_features(path):
        if feat.type == "exon":
            exons.append(feat)
        elif feat.id and any(strip_prefix(p) == gene_id for p in feat.parents):
            tid = strip_prefix(feat.id)
            transcripts[tid] = Transcript(tid, feat.type, feat.seqid, feat.start, feat.end, feat.strand,
                                          file_order=len(transcripts))
    if not transcripts:
        raise LookupError(f"No transcripts found for gene {gene_id}")
    for exon in exons:
        for parent in exon.parents:
            tx = transcripts.get(strip_prefix(parent))
            if tx is not None:
                tx.exons.append(exon)
    for tx in transcripts.values():
        tx.exons.sort(key=_exon_key(tx.strand))
    return sorted(transcripts.values(), key=lambda t: (t.isoform, t.file_order))


def _exon_key(strand: str):
    def key(exon: Feature):
        rank = exon.attributes.get("rank")
        if rank is not None and rank.isdigit():
            return int(rank)
        return -exon.start if strand == "-" else exon.start  # 5'->3' order on the transcript
    return key


def transcripts_table(transcripts: list[Transcript]):
    import pandas as pd

    return pd.DataFrame([
        {"transcript_id": t.id, "type": t.type, "is_first": i == 0, "chromosome": t.seqid, "start": t.start,
         "end": t.end, "strand": t.strand, "n_exons": len(t.exons)}
        for i, t in enumerate(transcripts)
    ])


def exons_table(tx: Transcript):
    import pandas as pd

    return pd.DataFrame([
        {"transcript_id": tx.id, "exon_number": i, "exon_id": strip_prefix(e.attributes.get("exon_id", e.id or "")),
         "chromosome": e.seqid, "start": e.start, "end": e.end, "length_bp": e.length, "strand": e.strand}
        for i, e in enumerate(tx.exons, start=1)
    ])

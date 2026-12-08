"""Independent cross-checks: our Python numbers must agree with standard tools.

* lengths   == ``samtools faidx`` index (.fai), exactly
* GC%       == ``seqkit fx2tab -g`` within a tolerance (seqkit also leaves N
               out of the denominator and rounds to 2 decimals)
* gene count == the corrected awk one-liner, exactly
* the expected chromosome set (1-5, Mt, Pt) is present
"""

from __future__ import annotations

from pathlib import Path


class CrossCheckError(AssertionError):
    pass


def read_fai(path: str | Path) -> dict[str, int]:
    out = {}
    for line in Path(path).read_text().splitlines():
        name, length = line.split("\t")[:2]
        out[name] = int(length)
    return out


def read_seqkit(path: str | Path) -> dict[str, float]:
    """Parse ``seqkit fx2tab -n -i -l -g -H`` output (header starts with '#')."""
    lines = Path(path).read_text().splitlines()
    header = [h.lstrip("#").strip() for h in lines[0].split("\t")]
    i_id, i_gc = header.index("id"), header.index("GC")
    return {f[i_id]: float(f[i_gc]) for f in (l.split("\t") for l in lines[1:] if l.strip())}


def read_awk_counts(path: str | Path) -> dict[str, int]:
    """Parse ``sort | uniq -c`` output: '<count> <seqid>'."""
    out = {}
    for line in Path(path).read_text().splitlines():
        if line.strip():
            count, seqid = line.split()
            out[seqid] = int(count)
    return out


def run(chrom_table, genes, fai: dict, seqkit: dict, awk: dict, expected: list[str], tol: float) -> list[str]:
    report, failures = [], []

    def check(ok: bool, msg: str):
        report.append(("PASS  " if ok else "FAIL  ") + msg)
        if not ok:
            failures.append(msg)

    seqs = list(chrom_table["sequence"])
    check(sorted(seqs) == sorted(expected), f"sequence set {seqs} == expected {expected}")
    for r in chrom_table.itertuples():
        check(fai.get(r.sequence) == r.length_bp, f"{r.sequence}: length {r.length_bp} == faidx {fai.get(r.sequence)}")
        theirs = seqkit.get(r.sequence, float("nan"))  # NaN if missing -> comparison fails
        check(abs(r.gc_pct - theirs) <= tol, f"{r.sequence}: GC% {r.gc_pct:.4f} vs seqkit {theirs:.2f} (tol {tol})")
    g = genes[genes["sequence"] != "Total"]
    for r in g.itertuples():
        check(awk.get(r.sequence, 0) == r.protein_coding_genes,
              f"{r.sequence}: protein-coding genes {r.protein_coding_genes} == awk {awk.get(r.sequence, 0)}")
    if failures:
        raise CrossCheckError("\n".join(failures))
    return report

"""Verify downloaded files against the checksum lists published by the provider.

* Ensembl publishes a ``CHECKSUMS`` file made with the BSD ``sum`` algorithm:
  ``<checksum> <blocks-of-1KiB> <filename>``.
* NCBI publishes ``md5checksums.txt``: ``<md5>  ./<filename>``.
"""

from __future__ import annotations

import hashlib
import shutil
import subprocess
from pathlib import Path


class ChecksumError(RuntimeError):
    """Raised when a downloaded file does not match its published checksum."""


def bsd_sum_python(path: str | Path) -> tuple[int, int]:
    """Pure-Python BSD ``sum`` (16-bit rotating checksum, size in 1 KiB blocks)."""
    checksum = 0
    size = 0
    with open(path, "rb") as fh:
        while chunk := fh.read(1 << 20):
            size += len(chunk)
            for byte in chunk:
                checksum = (checksum >> 1) + ((checksum & 1) << 15)
                checksum = (checksum + byte) & 0xFFFF
    return checksum, (size + 1023) // 1024


def bsd_sum(path: str | Path) -> tuple[int, int]:
    """BSD ``sum`` of a file; uses coreutils ``sum -r`` when available (fast)."""
    exe = shutil.which("sum")
    if exe:
        out = subprocess.run([exe, "-r", str(path)], check=True, capture_output=True, text=True)
        checksum, blocks = out.stdout.split()[:2]
        return int(checksum), int(blocks)
    return bsd_sum_python(path)


def md5(path: str | Path) -> str:
    """Hex MD5 digest of a file."""
    digest = hashlib.md5()
    with open(path, "rb") as fh:
        while chunk := fh.read(1 << 20):
            digest.update(chunk)
    return digest.hexdigest()


def _lookup(checksums_file: str | Path, remote_name: str) -> list[str]:
    for line in Path(checksums_file).read_text().splitlines():
        fields = line.split()
        if fields and fields[-1].lstrip("./") == remote_name:
            return fields
    raise ChecksumError(f"{remote_name} is not listed in {checksums_file}")


def verify_ensembl(path: str | Path, checksums_file: str | Path, remote_name: str) -> str:
    """Check ``path`` against an Ensembl ``CHECKSUMS`` file. Returns a report line."""
    fields = _lookup(checksums_file, remote_name)
    expected = (int(fields[0]), int(fields[1]))
    observed = bsd_sum(path)
    if observed != expected:
        raise ChecksumError(f"{remote_name}: BSD sum {observed} != expected {expected}")
    return f"OK\tbsd_sum\t{observed[0]} {observed[1]}\t{remote_name}"


def verify_ncbi(path: str | Path, checksums_file: str | Path, remote_name: str) -> str:
    """Check ``path`` against an NCBI ``md5checksums.txt`` file. Returns a report line."""
    expected = _lookup(checksums_file, remote_name)[0].lower()
    observed = md5(path)
    if observed != expected:
        raise ChecksumError(f"{remote_name}: MD5 {observed} != expected {expected}")
    return f"OK\tmd5\t{observed}\t{remote_name}"

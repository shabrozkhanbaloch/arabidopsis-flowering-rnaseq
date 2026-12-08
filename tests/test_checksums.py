"""Tests for arabi.checksums against the system `sum` and `md5sum` tools."""

import shutil
import subprocess

import pytest

from arabi import checksums


@pytest.fixture
def payload(tmp_path):
    path = tmp_path / "file.gz"
    path.write_bytes(bytes(range(256)) * 50)  # 12,800 bytes -> 13 blocks of 1 KiB
    return path


@pytest.mark.skipif(shutil.which("sum") is None, reason="coreutils `sum` not installed")
def test_python_bsd_sum_matches_coreutils(payload):
    out = subprocess.run(["sum", "-r", str(payload)], capture_output=True, text=True, check=True)
    expected = tuple(int(x) for x in out.stdout.split()[:2])
    assert checksums.bsd_sum_python(payload) == expected


def test_verify_ensembl_ok_and_mismatch(payload, tmp_path):
    value, blocks = checksums.bsd_sum_python(payload)
    listing = tmp_path / "CHECKSUMS"
    listing.write_text(f"{value} {blocks} remote.fa.gz\n1 1 other.fa.gz\n")
    assert checksums.verify_ensembl(payload, listing, "remote.fa.gz").startswith("OK")
    with pytest.raises(checksums.ChecksumError):
        checksums.verify_ensembl(payload, listing, "other.fa.gz")


def test_verify_ncbi(payload, tmp_path):
    listing = tmp_path / "md5checksums.txt"
    listing.write_text(f"{checksums.md5(payload)}  ./remote.fna.gz\n")
    assert checksums.verify_ncbi(payload, listing, "remote.fna.gz").startswith("OK")
    with pytest.raises(checksums.ChecksumError):
        checksums.verify_ncbi(payload, listing, "missing.fna.gz")

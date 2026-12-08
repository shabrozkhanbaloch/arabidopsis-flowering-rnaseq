"""Build the RNA-seq sample sheet from public ENA records.

The sheet (``config/samples.tsv``) is generated once and then kept with the
code, so every later run uses the same samples, URLs and MD5 checksums even
if ENA changes. Regenerate with::

    PYTHONPATH=src python -m arabi samplesheet --project PRJNA1010891 --out config/samples.tsv

Assumption (stated, not verified from the paper): the isolate prefix
(``1_``, ``2_``, ``3_``) is the growth cohort and is used as ``block``.
"""

from __future__ import annotations

import csv
import io
import urllib.request
import xml.etree.ElementTree as ET

PORTAL = "https://www.ebi.ac.uk/ena/portal/api/filereport"
BROWSER = "https://www.ebi.ac.uk/ena/browser/api/xml/"
RUN_FIELDS = "run_accession,sample_accession,sample_alias,library_layout,read_count,fastq_ftp,fastq_md5"

# (genotype, treatment) as written in BioSample -> analysis group name.
GROUPS = {("Col", "NV"): "Col_NV", ("ColFRI", "NV"): "FRI_NV", ("ColFRI", "V"): "FRI_V"}

COLUMNS = ["sample", "run", "biosample", "alias", "genotype", "treatment", "group", "block", "date",
           "isolate", "read_pairs", "fq1_url", "fq2_url", "fq1_md5", "fq2_md5"]


def _get(url: str) -> str:
    with urllib.request.urlopen(url, timeout=60) as resp:  # public, read-only API
        return resp.read().decode()


def parse_biosample_xml(text: str) -> dict[str, str]:
    """Return the ``TAG -> VALUE`` attributes of an ENA BioSample XML record."""
    root = ET.fromstring(text)
    return {a.findtext("TAG"): a.findtext("VALUE") for a in root.iter("SAMPLE_ATTRIBUTE")}


def assign_group(genotype: str, treatment: str) -> str:
    try:
        return GROUPS[(genotype, treatment)]
    except KeyError:
        raise ValueError(f"unexpected genotype/treatment: {genotype}/{treatment}") from None


def build_rows(runs: list[dict], attributes: dict[str, dict]) -> list[dict]:
    """Combine run records and BioSample attributes into sample-sheet rows.

    Rows are ordered by group, then by the submitter's sample number, and get
    readable names such as ``FRI_V_3``.
    """
    rows = []
    for r in runs:
        a = attributes[r["sample_accession"]]
        if r["library_layout"] != "PAIRED":
            raise ValueError(f"{r['run_accession']} is not paired-end")
        urls = ["https://" + u for u in r["fastq_ftp"].split(";")]
        md5s = r["fastq_md5"].split(";")
        rows.append({
            "run": r["run_accession"], "biosample": r["sample_accession"], "alias": r["sample_alias"],
            "genotype": a["genotype"], "treatment": a["treatment"],
            "group": assign_group(a["genotype"], a["treatment"]),
            "block": "B" + a["isolate"].split("_")[0], "date": a["collection_date"], "isolate": a["isolate"],
            "read_pairs": r["read_count"], "fq1_url": urls[0], "fq2_url": urls[1],
            "fq1_md5": md5s[0], "fq2_md5": md5s[1],
        })
    order = {g: i for i, g in enumerate(GROUPS.values())}
    rows.sort(key=lambda x: (order[x["group"]], int(x["alias"].rsplit("_", 1)[-1])))
    counter: dict[str, int] = {}
    for row in rows:
        counter[row["group"]] = counter.get(row["group"], 0) + 1
        row["sample"] = f"{row['group']}_{counter[row['group']]}"
    return rows


def fetch_sample_sheet(project: str) -> list[dict]:
    """Download run and BioSample metadata for ``project`` and build the rows."""
    text = _get(f"{PORTAL}?accession={project}&result=read_run&fields={RUN_FIELDS}&format=tsv")
    runs = list(csv.DictReader(io.StringIO(text), delimiter="\t"))
    attributes = {r["sample_accession"]: parse_biosample_xml(_get(BROWSER + r["sample_accession"])) for r in runs}
    return build_rows(runs, attributes)


def write_sheet(rows: list[dict], path: str) -> None:
    with open(path, "w", newline="") as fh:
        fh.write("# Generated from ENA by `python -m arabi samplesheet`. block = isolate prefix (assumed growth cohort).\n")
        writer = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

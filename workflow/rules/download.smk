# Task step 2: download the reference files and prove they are intact.

DOWNLOADS = {
    "arabidopsis_genome": dict(url=AT["fasta_url"], checksums=AT["fasta_checksums_url"], kind="ensembl"),
    "arabidopsis_annotation": dict(url=AT["gff3_url"], checksums=AT["gff3_checksums_url"], kind="ensembl"),
    "bacterium_genome": dict(url=BAC["fasta_url"], checksums=BAC["md5_url"], kind="ncbi"),
}
# Stage 2 needs the transcript sequences (cDNA = protein-coding, ncRNA = non-coding).
if config["rnaseq"]["enabled"]:
    _R = config["rnaseq"]
    DOWNLOADS["arabidopsis_cdna"] = dict(url=_R["cdna_url"], checksums=_R["cdna_checksums_url"], kind="ensembl")
    DOWNLOADS["arabidopsis_ncrna"] = dict(url=_R["ncrna_url"], checksums=_R["ncrna_checksums_url"], kind="ensembl")

# Unpacked file name in ref/ (the names used on the course slides) -> download name.
REF_FILES = {
    "genome.fa": "arabidopsis_genome",
    "genes.gff3": "arabidopsis_annotation",
    "bacterium.fa": "bacterium_genome",
}


rule download:
    """Fetch a file and its provider's checksum list, then verify it."""
    output:
        gz="resources/downloads/{name}.gz",
        checksums="resources/downloads/{name}.checksums",
        verified="resources/downloads/{name}.verified",
    wildcard_constraints:
        name="|".join(DOWNLOADS),
    params:
        url=lambda w: DOWNLOADS[w.name]["url"],
        checksums_url=lambda w: DOWNLOADS[w.name]["checksums"],
        kind=lambda w: DOWNLOADS[w.name]["kind"],
        remote=lambda w: Path(DOWNLOADS[w.name]["url"]).name,
    log:
        "logs/download_{name}.log",
    retries: 2
    shell:
        """
        (curl -fsSL --retry 3 -o {output.gz} {params.url}
         curl -fsSL --retry 3 -o {output.checksums} {params.checksums_url}
         {PY} verify --kind {params.kind} --file {output.gz} --checksums {output.checksums} \
             --remote-name {params.remote} --out {output.verified}) > {log} 2>&1
        """


rule decompress:
    """Unpack a verified download into ref/."""
    input:
        gz=lambda w: f"resources/downloads/{REF_FILES[w.file]}.gz",
        verified=lambda w: f"resources/downloads/{REF_FILES[w.file]}.verified",
    output:
        "ref/{file}",
    wildcard_constraints:
        file="|".join(f.replace(".", r"\.") for f in REF_FILES),
    shell:
        "gunzip -c {input.gz} > {output}"

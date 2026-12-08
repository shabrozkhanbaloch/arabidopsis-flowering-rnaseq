"""Turn ``snakemake --rulegraph`` output into a readable workflow diagram.

Snakemake's default graph uses random colours and internal rule names. This
module groups the steps into one labelled box per stage, gives each step a
short plain-English caption, hides the catch-all "all" rule and removes arrows
that only repeat a longer path. Fills are light Okabe-Ito hues, as in the
figures, so the black text stays readable.

Used by ``make diagram``::

    snakemake --rulegraph --nolock | python -m arabi diagram --out docs/workflow
"""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

# stage -> (cluster title, fill colour). Order sets the order of the boxes in the picture.
STAGES = {
    "data": ("Download and verify", "#CDE3F3"),
    "genome": ("Stage 1: genome", "#FBE3CC"),
    "rnaseq": ("Stage 2: RNA-seq", "#CCECE3"),
    "story": ("Stage 3: genotype and biological story", "#E4DDF0"),
    "report": ("Report", "#EEEEEE"),
}

# rule name -> (stage, caption shown under the rule name)
RULES = {
    "download": ("data", "genome, annotation, transcripts"),
    "decompress": ("data", "unpack verified files"),
    "sra_download": ("data", "RNA-seq reads from SRA"),
    "fasterq_dump": ("data", "convert to FASTQ, count reads"),
    "fastq_download": ("data", "RNA-seq reads from ENA"),
    "faidx": ("genome", "index the genome"),
    "chromosome_table": ("genome", "length and GC% per chromosome"),
    "bacterium_stats": ("genome", "GC% of E. coli"),
    "seqkit_gc": ("genome", "independent GC% check"),
    "gene_counts": ("genome", "protein-coding genes"),
    "awk_gene_counts": ("genome", "independent gene count"),
    "gene_transcripts": ("genome", "FLC exons"),
    "compare": ("genome", "GC% by compartment, submission"),
    "figure": ("genome", "Figure 1"),
    "crosscheck": ("genome", "compare with standard tools"),
    "slide_commands": ("genome", "course commands, for comparison"),
    "run_info": ("genome", "versions and checksums"),
    "fastp": ("rnaseq", "trim reads, read QC"),
    "salmon_gentrome": ("rnaseq", "transcripts + genome decoy"),
    "salmon_index": ("rnaseq", "build index"),
    "salmon_quant": ("rnaseq", "count reads per transcript"),
    "tx2gene": ("rnaseq", "transcript to gene table"),
    "multiqc": ("rnaseq", "QC report for all samples"),
    "rnaseq_qc": ("rnaseq", "QC table and warnings"),
    "deseq2": ("rnaseq", "tximport + DESeq2"),
    "positive_control": ("rnaseq", "FLC sanity check"),
    "rnaseq_figures": ("rnaseq", "Figures 2-6, S1-S2"),
    "minimap2_index": ("story", "genome index for read alignment"),
    "chrom_align": ("story", "align reads, keep chromosome 4"),
    "call_variants": ("story", "DNA differences, all plants"),
    "genotype_report": ("story", "FRI allele per plant, inherited segment"),
    "flc_dependent": ("story", "genes FRI changes and cold reverses"),
    "sensitivity": ("story", "do results hold with hidden factors removed?"),
    "story_figures": ("story", "Figures 7-9, S3"),
    "variation": ("story", "what drives PC1; Figures S4-S5"),
    "gsea": ("story", "pathway test on GO processes (fgsea)"),
    "pathway_report": ("story", "pathway summary, Figure S6"),
    "figures_readme": ("report", "every figure explained"),
}

# Rules left out of the picture: "all" only collects the final files, so its arrows add clutter.
HIDDEN = {"all"}

_NODE = re.compile(r'^\s*(\d+)\[label = "([^"]+)".*\];\s*$')
_EDGE = re.compile(r"^\s*(\d+)\s*->\s*(\d+)")


def transitive_reduction(edges: set[tuple[str, str]]) -> set[tuple[str, str]]:
    """Drop an arrow a -> c when c can also be reached from a through other steps.

    The dependency order stays the same; only arrows that repeat what a longer path
    already shows are removed, which is what makes the raw rule graph look tangled.
    """
    children: dict[str, set[str]] = {}
    for a, b in edges:
        children.setdefault(a, set()).add(b)

    def reachable(start: str, skip: tuple[str, str]) -> set[str]:
        seen, stack = set(), [start]
        while stack:
            n = stack.pop()
            for c in children.get(n, ()):
                if (n, c) != skip and c not in seen:
                    seen.add(c)
                    stack.append(c)
        return seen

    return {(a, b) for a, b in edges if b not in reachable(a, (a, b))}


def restyle(dot: str) -> str:
    """Return a new DOT graph: one box per stage, captions, no redundant arrows."""
    nodes, edges = {}, set()
    for line in dot.splitlines():
        m = _NODE.match(line)
        if m:
            nodes[m.group(1)] = m.group(2)
        elif (e := _EDGE.match(line)):
            edges.add((e.group(1), e.group(2)))
    nodes = {k: v for k, v in nodes.items() if v not in HIDDEN}
    edges = transitive_reduction({(a, b) for a, b in edges if a in nodes and b in nodes})

    out = ['digraph workflow {',
           '  graph [rankdir=TB, nodesep=0.20, ranksep=0.40, fontname="Helvetica", fontsize=12,'
           ' bgcolor="white", newrank=true];',
           '  node [shape=box, style="rounded,filled", fontname="Helvetica", fontsize=10, color="#555555",'
           ' penwidth=0.6, margin="0.10,0.04"];',
           '  edge [color="#777777", arrowsize=0.6, penwidth=0.7];']
    for key, (title, fill) in STAGES.items():
        members = [(nid, name) for nid, name in nodes.items() if RULES.get(name, ("report",))[0] == key]
        if not members:
            continue
        out.append(f'  subgraph cluster_{key} {{ label=<<b>{title}</b>>; style="rounded,filled";'
                   f' fillcolor="#FAFAFA"; color="#BBBBBB"; labeljust=l;')
        for nid, name in members:
            caption = RULES.get(name, ("report", ""))[1]
            # Graphviz rejects an empty <font> element, so rules without a caption get the name only.
            label = f'<<b>{name}</b><br/><font point-size="8">{caption}</font>>' if caption else f"<<b>{name}</b>>"
            out.append(f'    {nid} [label={label}, fillcolor="{fill}"];')
        out.append("  }")
    out += [f"  {a} -> {b}" for a, b in sorted(edges, key=lambda e: (int(e[0]), int(e[1])))]
    out.append("}")
    return "\n".join(out)


def render(dot: str, out_prefix: str | Path) -> None:
    """Write ``<prefix>.dot``, ``.svg`` and ``.png`` (200 dpi) using Graphviz."""
    out_prefix = Path(out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    styled = restyle(dot)
    out_prefix.with_suffix(".dot").write_text(styled)
    for fmt, extra in (("svg", []), ("png", ["-Gdpi=200"])):
        subprocess.run(["dot", f"-T{fmt}", *extra, "-o", str(out_prefix.with_suffix(f".{fmt}"))],
                       input=styled, text=True, check=True)

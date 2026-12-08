#!/usr/bin/env bash
# The commands from the course slide "First Linux look at the TAIR10 genome" (Codanics
# bioinformatics course, Dr Aammar Tufail), unchanged, so their output can be compared with the workflow's results.
#
# NOTE: command 4 counts ALL genes per chromosome (any biotype), not only
# protein-coding ones; the workflow's gene_counts rule fixes this.
#
# Usage: 02_explore_genome.sh ref/genome.fa ref/genes.gff3
set -euo pipefail
FA=${1:-ref/genome.fa}
GFF=${2:-ref/genes.gff3}

echo "# 1) Chromosome names and lengths"
[ -s "$FA.fai" ] || samtools faidx "$FA"   # reuse the index if the workflow already built it
cut -f1,2 "$FA.fai"

echo; echo "# 2) Base composition (GC%) per chromosome  [name, length, GC]"
seqkit fx2tab -n -i -g -l "$FA"

echo; echo "# 3) Count protein-coding genes in the annotation"
awk '$3=="gene"' "$GFF" | grep -c 'biotype=protein_coding'

echo; echo "# 4) Genes per chromosome (ALL biotypes, as on the slide)"
awk '$3=="gene"{print $1}' "$GFF" | sort | uniq -c

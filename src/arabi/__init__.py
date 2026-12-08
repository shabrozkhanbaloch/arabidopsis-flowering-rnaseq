"""arabi: small, single-purpose modules for a first look at the Arabidopsis genome.

Modules
-------
checksums    verify downloaded files (Ensembl BSD ``sum`` / NCBI MD5)
seqio        open plain or gzipped text files
fasta_stats  per-sequence length, GC%, N count
gff          streaming GFF3 parser
gene_counts  protein-coding genes per chromosome
transcript   exons of a gene's first transcript
compare      compartment-level GC% vs a bacterium + submission text
figure       publication-ready figure (colour-blind-safe palette)
crosscheck   independent checks against samtools / seqkit / awk
cli          command-line entry point (``python -m arabi``)
"""

__version__ = "1.0.0"

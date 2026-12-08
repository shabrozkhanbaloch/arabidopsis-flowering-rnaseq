# Notes on the course task

The genome stage started from an exercise in the Codanics bioinformatics course by Dr Aammar Tufail, "First Linux
look at the TAIR10 genome". Special thanks to both. Back to
the [README](../README.md).

## The course task, in short

1. Set up a conda environment.
2. Download the TAIR10 genome and gene annotation (GFF3) from Ensembl Plants.
3. Make a table of every chromosome with its length and GC%, including the mitochondrion (Mt) and chloroplast (Pt).
4. Count the protein-coding genes on each chromosome.
5. Find gene AT5G10140 (*FLC*) and count the exons of its first transcript.

Deliverable: the table, plus three sentences comparing nuclear, chloroplast and mitochondrial GC% with a bacterial
genome. This project answers all five in `results/SUBMISSION.md` and then goes much further (the RNA-seq stages).

## Differences from the course slide commands

The slide commands are kept in `workflow/scripts/02_explore_genome.sh`. Their output is saved to
`results/qc/slide_commands_output.txt` for comparison. The workflow changes four things:

1. Slide command 4 counts **all** genes per chromosome. The task asks for protein-coding genes only.
2. `grep biotype=protein_coding` searches the whole line. The workflow reads the `biotype` field itself.
3. The slides pin no data release and do not check downloads.
4. The FLC exon count is computed by a script with a stated rule for which transcript is "first".

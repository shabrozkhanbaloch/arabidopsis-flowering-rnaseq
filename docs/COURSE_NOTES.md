# Notes on the course task

The genome stage started from a course exercise; the task slides are in [course/](course/). Back to the [README](../README.md).

## Differences from the course slide commands

The slide commands are kept in `workflow/scripts/02_explore_genome.sh`. Their output is saved to
`results/qc/slide_commands_output.txt` for comparison. The workflow changes four things:

1. Slide command 4 counts **all** genes per chromosome. The task asks for protein-coding genes only.
2. `grep biotype=protein_coding` searches the whole line. The workflow reads the `biotype` field itself.
3. The slides pin no data release and do not check downloads.
4. The FLC exon count is computed by a script with a stated rule for which transcript is "first".

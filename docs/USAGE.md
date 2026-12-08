# Usage: outputs, settings, troubleshooting

Back to the [README](../README.md). Step-by-step guide from an empty computer: [REPRODUCE.md](REPRODUCE.md).

## Quick start

```bash
./install.sh                 # one-time setup, including RNA-seq tools (10-20 minutes)
conda activate arabidopsis
make run CORES=16            # downloads ~31 GB of RNA-seq reads; 2-3 hours on 16 cores
```

Only want stage 1? Set `rnaseq: enabled: false` in `config/config.yaml` and use `./install.sh --genome-only`;
the run then downloads ~50 MB and takes a few minutes.

Optional: `make test` runs the self-tests in under a minute, `make dry-run` lists the steps without running
them, and `make diagram` redraws the workflow picture.

You need Linux and a conda installation ([Miniforge](https://github.com/conda-forge/miniforge#install) is the
simplest). Everything else is installed by `install.sh`.

## What you get

| File | What it answers |
| --- | --- |
| `results/SUBMISSION.md` | All answers in one place: tables, summary sentences, FLC exon count |
| `results/tables/chromosome_table.tsv` | Length and GC% of each chromosome, Mt and Pt |
| `results/tables/protein_coding_genes_per_chromosome.tsv` | Protein-coding genes per chromosome |
| `results/tables/AT5G10140_transcripts.tsv` | All versions (transcripts) of the FLC gene and their exon counts |
| `results/tables/AT5G10140_first_transcript_exons.tsv` | Position and size of each exon in the first transcript |
| `results/tables/gc_by_compartment.tsv` | GC% of nucleus, chloroplast and mitochondrion vs *E. coli* |
| `results/figures/figure1_gc_and_genes.*` | The figure (PDF, SVG, 600 dpi PNG and TIFF) |
| `results/figures/figure1_gc_and_genes_legend.md` | Figure legend and a plain-language explanation |
| `results/qc/crosscheck.txt` | Proof that our numbers match standard tools |
| `results/run_info.txt` | Date, data release, file checksums and tool versions of the run |
| **Stage 2** | |
| `results/figures/README.md` | **Every figure explained in plain language, with the numbers filled in** |
| `results/figures/figure2-6*`, `figureS1-S2*` | RNA-seq figures (PDF, SVG, 600 dpi PNG); source data for 2-6 (S1-S2 use the DESeq2 tables) |
| `results/rnaseq/deseq2/<comparison>.tsv` | Every gene: fold change, adjusted P value, up/down call, "near FRI" flag |
| `results/rnaseq/deseq2/summary.tsv` | Number of genes up and down in each comparison |
| `results/rnaseq/qc/sample_qc.tsv` | Reads, mapping rate and library type per sample |
| `results/rnaseq/qc/positive_control.txt` | Does FLC behave as expected? |
| `results/rnaseq/multiqc/multiqc_report.html` | Interactive quality report for all samples |
| **Stage 3** | |
| `results/figures/figure7-9*`, `figureS3*` | Flowering pathway, FRI vs cold effects, FLC vs its targets, genotype check |
| `results/rnaseq/genotype/genotype_report.txt` | FRI allele of every plant, read from its own reads; the inherited DNA segment |
| `results/rnaseq/flc_dependent_genes.tsv` | Genes changed by FRI and changed back by cold (pattern expected of FLC targets) |
| `results/figures/figureS4*`, `figureS5*` | What the largest differences between plants follow; do results hold with hidden factors removed |
| `results/rnaseq/variation/report.txt` | Plain-text summary of both checks |
| `results/rnaseq/sensitivity/summary.tsv` | Genes kept, lost and gained when 1-3 hidden factors are added |
| `results/rnaseq/pathways_report.txt`, `pathways/<comparison>.tsv` | Pathway analysis: processes that shift in each comparison, with the genes that drive them |

## Key terms

| Term | Meaning |
| --- | --- |
| Genome | All the DNA of an organism, written in four letters: A, C, G, T |
| Chromosome | One long DNA molecule. Arabidopsis has five in the cell nucleus |
| Mt, Pt | The small separate genomes of the mitochondrion (energy) and the plastid, i.e. chloroplast (photosynthesis) |
| GC% | Share of the letters that are G or C. Here: (G+C) / (A+C+G+T) x 100. Unknown letters (N) are left out |
| Gene | A stretch of DNA that holds the instructions for one product, usually a protein |
| Transcript | One version of a gene's message. A gene can have several |
| Exon | A piece of the transcript that is kept. The pieces between exons (introns) are cut out |
| FASTA | Text file format for DNA sequences (`ref/genome.fa`) |
| GFF3 | Table format that says where each gene, transcript and exon lies (`ref/genes.gff3`) |
| TAIR10 | The reference version of the Arabidopsis genome used here |
| RNA-seq | Reading the messages (RNA) that genes send out. More messages from a gene means the gene is more active |
| Read | One short piece of sequence produced by the machine. Each sample here has 6-10 million read pairs |
| FLC | A gene that stops the plant from flowering. FRI switches it on; a long cold spell switches it off |
| FRI | A gene that switches FLC on. The common lab strain Col carries a broken copy; Col-FRI carries a working one |
| Vernalisation | Exposure to a long cold period (a simulated winter), which allows many plants to flower afterwards |
| Fold change | How many times higher or lower a gene's activity is in one group than another. log2 fold change 1 = twice as high |
| Adjusted P value | How likely a change this large would appear by chance, corrected for testing thousands of genes at once |

## Changing settings

Edit `config/config.yaml`, then run `make run` again. For example:

- `gene_of_interest`: look up a different gene
- `bacterium`: compare with another bacterium (give a FASTA URL and its MD5 list)
- `ensembl_release`: move to a newer release (update the URLs too)
- `rnaseq: enabled`: switch the RNA-seq stage on or off
- `rnaseq: fastq_source`: `sra_aws` (fast) or `ena` (gzipped FASTQ from EBI, can be slow)
- `rnaseq: alpha`, `lfc_threshold`: false discovery rate and fold-change cut-off
- `rnaseq: marker_genes`: genes shown in Figure 5

## Project layout

```text
install.sh              set up the environment
Makefile                short commands (make run, make test, ...)
environment.yml         pinned software list
environment.lock.txt    exact package list (written by install.sh)
config/config.yaml      all settings: data URLs, release, gene, bacterium, RNA-seq options
config/samples.tsv      the 24 RNA-seq samples (groups, URLs, checksums)
workflow/Snakefile      the workflow; steps live in workflow/rules/*.smk
workflow/envs/          pinned tool environments for the RNA-seq and genotype steps
workflow/scripts/       the original slide commands; deseq2.R, sensitivity.R, gsea.R
src/arabi/              Python modules, one job each
tests/                  self-tests with tiny example files and synthetic RNA-seq results
docs/                   workflow diagram, methods, usage, paper comparison, course slides
ref/, resources/        downloaded data (created by the workflow)
results/, logs/         outputs and logs (created by the workflow)
PLAN.md                 task plan and checklist
```

## Troubleshooting

| Problem | Fix |
| --- | --- |
| `No conda/mamba found` | Install Miniforge, open a new terminal, run `./install.sh` again |
| `snakemake: command not found` | Run `conda activate arabidopsis` first |
| Download fails | Check your internet connection and run `make run` again. Finished steps are not repeated |
| `ChecksumError` | The file arrived damaged or changed on the server. Delete `resources/downloads/` and rerun |
| `CrossCheckError` | Two methods disagree. `logs/crosscheck.log` names the failing check |
| RNA-seq downloads are very slow | Keep `fastq_source: sra_aws`; limit parallel downloads with `snakemake --resources downloads=4` |
| `read pairs ... != expected` | The SRA file is incomplete. Delete it from `resources/sra/` and rerun |
| QC warning about mapping rate | See `results/rnaseq/qc/warnings.txt` and the MultiQC report; consider removing the sample |
| `Directory cannot be locked` | A previous run was interrupted. Run `snakemake --unlock`, then `make run` |
| Need a clean start | `make clean` removes results and logs (`git checkout results/` brings back the published ones); `make clean-all` also removes downloads |

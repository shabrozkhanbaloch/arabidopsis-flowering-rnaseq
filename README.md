# Arabidopsis genome basics

A first look at the genome of *Arabidopsis thaliana*, the standard model plant, in three stages:

1. **Genome.** Download the reference genome, measure each chromosome, count its genes, and compare its
   DNA composition with a bacterium.
2. **Gene activity (RNA-seq).** Measure how active every gene is in leaves of three groups of plants, and
   find the genes that change when the plant carries the FRI gene or has been through a winter.
3. **The biological story.** Check each plant's genotype from its own reads, find the genes that FRI changes
   and winter changes back, and draw the flowering switch with the measured changes.

One command runs everything, and every number can be traced back to its source file.

![Workflow](docs/workflow.png)

*The workflow: each box is one step; arrows show which step feeds which. [SVG version](docs/workflow.svg).*

## Quick start

```bash
./install.sh                 # one-time setup, including RNA-seq tools (10-20 minutes)
conda activate arabidopsis
make run CORES=16            # downloads ~10 GB of RNA-seq data; about 1-2 hours on 16 cores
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
| `results/SUBMISSION.md` | All answers in one place: tables, draft sentences, FLC exon count |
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
| `results/figures/figure2-6*`, `figureS1-S2*` | RNA-seq figures (PDF, SVG, 600 dpi PNG) and their source data |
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

## How it works

The workflow is written in [Snakemake](https://snakemake.readthedocs.io). Each step is one rule, and each
rule calls one Python module in `src/arabi/`. Snakemake only reruns a step when its inputs, settings or
code change.

| Step | What happens | Rule file | Module |
| --- | --- | --- | --- |
| 1. Download | Fetch genome, annotation and *E. coli* genome. Check each file against the checksum published by its provider | `download.smk` | `checksums.py` |
| 2. Measure | Count A, C, G, T and N on each sequence, compute length and GC% | `genome_stats.smk` | `fasta_stats.py` |
| 3. Count genes | Read the annotation and count genes marked `biotype=protein_coding` per chromosome | `annotation.smk` | `gff.py`, `gene_counts.py` |
| 4. FLC exons | Find the transcripts of AT5G10140, pick the first (lowest number, `.1`), count its exons | `annotation.smk` | `transcript.py` |
| 5. Compare | Pool chromosomes by compartment, compare GC% with *E. coli*, write `SUBMISSION.md` | `report.smk` | `compare.py` |
| 6. Figure | Draw the figure and write its legend and source data | `report.smk` | `figure.py` |
| 7. Check | Compare lengths with `samtools faidx`, GC% with `seqkit`, gene counts with `awk`. The run stops if any differ | `report.smk` | `crosscheck.py` |

Run any module by hand with `PYTHONPATH=src python -m arabi --help`.

## Stage 2: gene activity (RNA-seq)

**Question.** How do the FRI gene and a simulated winter change gene activity in leaves, and does FLC behave
as expected (switched on by FRI, switched off by cold)?

**Data.** Public leaf RNA-seq from the Runcie lab (ENA project PRJNA1010891; Huang, Schmitt & Runcie,
*New Phytologist* 2024). 24 samples, paired-end Illumina reads. `config/samples.tsv` lists every sample and
was built from the public records with `python -m arabi samplesheet`.

| Group | Plants | Samples |
| --- | --- | --- |
| Col, not vernalised | lab strain, broken FRI | 12 |
| Col-FRI, not vernalised | working FRI | 6 |
| Col-FRI, vernalised | working FRI, after a simulated winter | 6 |

**Comparisons.** (1) Col-FRI vs Col: the effect of FRI. (2) Vernalised vs not vernalised Col-FRI: the effect
of cold. (3) Vernalised Col-FRI vs Col: does cold bring plants back to the Col state?

**Steps.**

| Step | Tool | What it does |
| --- | --- | --- |
| Get reads | sra-tools | Download from the NCBI SRA mirror on AWS, validate, convert to FASTQ, check read counts |
| Clean | fastp | Remove adapter sequence and low-quality ends; quality report per sample |
| Count | salmon | Match reads to the 54,013 known transcripts; the genome is used as a decoy so stray reads are not forced onto genes. All samples are counted as unstranded (`salmon_libtype: IU`, see below) |
| Gene totals | tximport | Add up transcripts per gene, keeping transcript length information |
| Test | DESeq2 + apeglm | Compare groups, correcting for growth cohort and sampling day (`~ block + date + group`). A gene counts as changed if its change is significantly larger than 2-fold (FDR 5%) |
| Check | Python | QC table and warnings; FLC positive control |
| Report | MultiQC, Python | QC report, Figures 2-6 and S1-S2, plain-language figure guide |

Statistical details: genes with fewer than 10 reads in at least 6 samples are not tested. Significance uses
DESeq2's `lfcThreshold = 1` test, so the false discovery rate refers to the 2-fold cut-off itself. apeglm
shrinkage is used only for ranking and plots. Organelle genes (chromosomes Mt and Pt, 247 genes) are not
tested, because the share of organelle RNA varies between library preparations; the mitochondrial gene atp9
otherwise showed a huge false change. Genes within 1 Mb of FRI are flagged, because Col-FRI carries
a chromosome segment from another strain around FRI.

**Limits.** The isolate prefix in the public records (1, 2, 3) is used as a block. The paper does not explain
it; each block holds one plant per Col-FRI group per sampling day, so it is most likely a tray. There is no vernalised Col group, so the cold effect is measured
only in plants with FRI. A changed gene is associated with the treatment, not proven to be caused by it.

**Library type.** salmon's automatic check (`-l A`) called 23 of 24 samples unstranded but guessed
FRI_NV_4 as stranded, which left only 77% of its reads mapped. Counted as unstranded like the rest
(`salmon_libtype: IU`), FRI_NV_4 maps 97.4%, in line with the others (93–97%), so the guess was wrong.
Unstranded reads cannot tell FLC apart from COOLAIR, the antisense message made from the same stretch of DNA.

**A mislabelled sample, confirmed from DNA.** Col_NV_10 is labelled Col, but:

- its FLC level matches Col-FRI, not Col;
- three genes inside the inherited FRI segment read zero, as in every Col-FRI plant;
- its own reads carry the working (Col-FRI) FRI spelling in 52 of 52 reads. Every other Col plant has 0-3 such
  reads out of 45-152, and every Col-FRI plant has 98-100%.

It is a Col-FRI plant, so it is left out of the statistics (`exclude_samples: [Col_NV_10]` in
`config/config.yaml`; set it to `[]` to keep it). It still appears in the read-QC and genotype figures.

## Stage 3: the biological story

**Question.** Does the data tell one consistent story about how FRI and winter control flowering?

| Step | Tool | What it does |
| --- | --- | --- |
| Genotype | minimap2, bcftools | Align each plant's reads to chromosome 4 and read the DNA spelling at FRI. Calls are made without the labels, so a mix-up shows |
| Inherited segment | Python | Trace how far the Col-FRI-only spellings extend along chromosome 4 (0.01-1.07 Mb here, from 735 sites) |
| FLC-dependent genes | Python | Genes FRI changes and cold changes back (plain test, FDR 5%), excluding the inherited segment and transcripts lying on FLC itself |
| Story figures | Python | Figure 7 pathway map with measured changes; Figure 8 FRI effect vs cold effect; Figure 9 FLC vs FT and SOC1 per plant |
| Main variation | Python | Score each plant on gene sets with a known job (red pigment, light harvesting, clock, leaf ageing) and see which ones PC1 and PC2 follow (Figure S4) |
| Sensitivity | DESeq2 | Estimate unrecorded variation from the residuals (as in RUVr) and refit with 1-3 hidden factors; compare with the main results (Figure S5) |

**What we found.**

- FRI raises FLC about 100-fold and winter lowers it about 66-fold, back to the Col level.
- Six genes pass the "changed by FRI, changed back by cold" test: FLC itself, its three known targets FT, SOC1 and
  TSF (all held down by FLC and released by cold), and two others (AT5G10740, DIN10).
- A seventh, AT5G01675, is a non-coding transcript lying on the FLC gene. With unstranded reads it shares reads with
  FLC, so it is reported separately and not counted.
- Cold does more than reset FLC. It also lowers two other flowering brakes (FLM/MAF1, MAF3) and raises AGL19, a
  flowering gene that cold switches on without FLC.
- Across plants, more FLC goes with less FT (Spearman ρ = -0.44) and less SOC1 (ρ = -0.57).
- The largest difference between plants (PC1, 33%) is not the treatment. It follows a light-stress axis: red pigment
  (anthocyanin) genes at one end (r = -0.95), light-harvesting genes at the other (r = 0.84). Its extremes are Col
  plants. PC2 (21%) follows the sampling day and leaf ageing.
- The conclusions hold when that variation is removed. With 1-3 hidden factors in the model, all 40 cold-responsive
  genes stay significant, and so do all seven flowering genes. Fold changes agree with the main analysis (rank
  correlation 0.97 or more). The main analysis keeps no hidden factors, because factors estimated from the same 23
  plants make the test less cautious.

**Still open** (see [PLAN.md](PLAN.md), section 16):

- pathway tests on all genes;
- what the block (isolate prefix) means, and how the 12 Col plants were grown (not in the paper).

### Comparison with the paper

Huang, Schmitt & Runcie (2024) used this RNA-seq to find genes that keep a memory of winter in Col-FRI leaves.

**Design, as the paper describes it.** Col-FRI plants were sown, grown 8 days in short days, given 6 weeks at
4 °C, then grown 14 or 18 days in the warm. Non-vernalised plants were sown later so that they matched in size.
One leaf (about leaf 10) was taken per plant, three plants per treatment on each of two days. Our sample
sheet agrees: the two sampling days (8 and 12 November 2013) are 4 days apart, with 3 FRI_V and 3 FRI_NV
plants on each. Leaf 10 formed after the cold in these plants, so our cold effect is the response of a leaf
grown after winter.

**Methods.** The paper used TopHat, featureCounts and limma-voom on the 12 Col-FRI plants. We used salmon,
tximport and DESeq2 on all 24 plants (23 after removing Col_NV_10), with block and day in the model.

**Result.** The paper names seven top genes for the cold effect, all at FDR < 0.001: FLM, TSF, FLC, MAF3, SOC1,
AGL19 and FT. Our cold comparison (plain test) finds the same seven:

| Gene | Paper rank | Our rank | Our change with cold | Our FDR |
| --- | --- | --- | --- | --- |
| FLM/MAF1 | 1 | 1 | 15× down | 1e-37 |
| TSF | 2 | 6 | 13× up | 3e-17 |
| FLC | 3 | 2 | 66× down | 6e-37 |
| MAF3 | 4 | 4 | 10× down | 5e-18 |
| SOC1 | 5 | 8 | 3.9× up | 2e-10 |
| AGL19 | 6 | 5 | 6.7× up | 1e-17 |
| FT | 7 | 3 | 8.2× up | 6e-20 |

The only gene in our top eight that the paper does not name is AT5G10740 (rank 7), a protein phosphatase.
SOC1 rises 3.9-fold, but the data cannot rule out a rise below 2-fold, so it misses our stricter 2-fold test while passing the plain test.

**Where the records and the paper differ.**

- The paper says six libraries, 9 million 50 bp read pairs. The public records hold 24 libraries of 94 bp
  read pairs, 6-10 million each.
- The paper does not mention the 12 Col plants, or Col_NV_10, which our DNA check shows is a Col-FRI plant.
- The paper does not explain the isolate prefix (our block).

**What our analysis adds.** The Col comparison shows FRI raises FLC about 100-fold and that cold brings FLC,
FT, SOC1 and TSF back to the Col level, while FLM, MAF3 and AGL19 change with cold beyond anything FRI did.
That split matches the paper's later finding that FLC and the other MADS-box genes behave differently.

## Figures

**[results/figures/README.md](results/figures/README.md) explains every figure in plain language**: what it
shows, how to read it, and what it tells us, with the numbers filled in from the results.

| Figure | Content |
| --- | --- |
| 1 | GC% and protein-coding genes per chromosome, Mt, Pt and *E. coli* |
| 2 | Sequencing quality: reads per sample, share matched to genes |
| 3 | Which samples look alike: PCA and sample distance map |
| 4 | Volcano plots: genes that change in each comparison |
| 5 | FLC, FT, SOC1 and FRI in every sample |
| 6 | Heatmap of the most changed genes |
| 7 | The flowering switch: known links, with the changes measured here |
| 8 | Each gene's FRI effect against its cold effect |
| 9 | FLC against FT and SOC1, plant by plant |
| S1, S2 | Model checks: MA plots and dispersion |
| S3 | Genotype from the reads: FRI allele per plant, inherited DNA segment |
| S4 | What the largest differences between plants follow (light stress, not treatment) |
| S5 | Sensitivity: genes and flowering-gene changes with 0-3 hidden factors |

Figure standards (Nature artwork guidelines):

- 183 mm wide (double column; Figure 8 single column, 89 mm), Arial at 5-8 pt, gene names in italics
- category labels (sample, group, chromosome names) at 45°; numeric axes horizontal
- vector PDF and SVG with editable text, plus 600 dpi PNG
- groups: Okabe-Ito colours validated for colour blindness, each group also with its own marker shape
- continuous scales: Crameri's scientific colour maps (*batlow* sequential, *vik* diverging with symmetric
  limits), which are perceptually even and readable in colour-blind vision and greyscale
- bars start at zero; every point is shown where the sample size is small
- the plotted numbers are saved as source data next to each figure

## Reproducibility

- **Same data:** Ensembl Plants release 63 is pinned in `config/config.yaml`, and every download is checked against its published checksum. The RNA-seq sample list, with URLs and checksums, is kept in `config/samples.tsv`. SRA files are validated with `vdb-validate`, and read counts must match the public records.
- **Same software:** `environment.yml` pins tool versions, and `environment.lock.txt` records the exact packages. Rebuild them with `./install.sh --from-lock`. The RNA-seq tools have their own pinned environments (`workflow/envs/*.yaml`, exact builds in `*.linux-64.pin.txt`).
- **Same answers:** `results/qc/crosscheck.txt` compares each number with an independent tool. FLC is a built-in positive control for the RNA-seq part. `make test` checks the code on small files whose answers were worked out by hand.
- **Record:** `results/run_info.txt` stores what was run, when, and with which versions; `results/rnaseq/deseq2/sessionInfo.txt` lists the R packages.

## Changing settings

Edit `config/config.yaml`, then run `make run` again. For example:

- `gene_of_interest`: look up a different gene
- `bacterium`: compare with another bacterium (give a FASTA URL and its MD5 list)
- `ensembl_release`: move to a newer release (update the URLs too)
- `rnaseq: enabled`: switch the RNA-seq stage on or off
- `rnaseq: fastq_source`: `sra_aws` (fast) or `ena` (gzipped FASTQ from EBI, can be slow)
- `rnaseq: alpha`, `lfc_threshold`: false discovery rate and fold-change cut-off
- `rnaseq: marker_genes`: genes shown in Figure 5

## Differences from the course slide commands

The slide commands are kept in `workflow/scripts/02_explore_genome.sh`. Their output is saved to
`results/qc/slide_commands_output.txt` for comparison. The workflow changes four things:

1. Slide command 4 counts **all** genes per chromosome. The task asks for protein-coding genes only.
2. `grep biotype=protein_coding` searches the whole line. The workflow reads the `biotype` field itself.
3. The slides pin no data release and do not check downloads.
4. The FLC exon count is computed by a script with a stated rule for which transcript is "first".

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
workflow/scripts/       the original slide commands; deseq2.R
src/arabi/              Python modules, one job each
tests/                  self-tests with tiny example files and synthetic RNA-seq results
docs/                   workflow diagram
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
| Need a clean start | `make clean` removes results; `make clean-all` also removes downloads |

## Data and software

- Genome and annotation: *A. thaliana* TAIR10, [Ensembl Plants](https://plants.ensembl.org/Arabidopsis_thaliana/Info/Index) release 63
- Bacterium: *Escherichia coli* K-12 MG1655, NCBI RefSeq GCF_000005845.2
- RNA-seq: ENA PRJNA1010891; Huang, Schmitt & Runcie (2024) *New Phytologist* 242:947, doi:10.1111/nph.19680
- Tools: Snakemake (Mölder et al. 2021, *F1000Research*), SAMtools (Danecek et al. 2021, *GigaScience*),
  SeqKit (Shen et al. 2016, *PLoS ONE*), fastp (Chen et al. 2018, *Bioinformatics*), salmon (Patro et al. 2017,
  *Nature Methods*), tximport (Soneson et al. 2015, *F1000Research*), DESeq2 (Love et al. 2014, *Genome Biology*), RUVr residual factors (Risso et al. 2014, *Nature Biotechnology*, doi:10.1038/nbt.2931),
  apeglm (Zhu et al. 2019, *Bioinformatics*), MultiQC (Ewels et al. 2016, *Bioinformatics*),
  minimap2 (Li 2018, *Bioinformatics*), BCFtools (Danecek et al. 2021, *GigaScience*)
- Biology behind Figure 7: see the source list at the end of [results/figures/README.md](results/figures/README.md)
- Colours: Okabe M. & Ito K. (2008) *Color Universal Design*; Crameri F., Shephard G. E. & Heron P. J. (2020)
  *Nature Communications* 11:5444

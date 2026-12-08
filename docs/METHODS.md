# Methods and limits

How each stage works, the statistics, the checks, and what this data can and cannot show. Back to the [README](../README.md).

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
| Test | DESeq2 + apeglm | Compare groups, correcting for plant batch (most likely a tray) and sampling day (`~ block + date + group`). A gene counts as changed if its change is significantly larger than 2-fold (FDR 5%) |
| Check | Python | QC table and warnings; FLC positive control |
| Report | MultiQC, Python | QC report, Figures 2-6 and S1-S2, plain-language figure guide |

Statistical details: a gene is tested only if it has at least 10 reads in at least 6 samples. Significance uses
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
| Pathways | fgsea | Rank every tested gene by its DESeq2 statistic and test GO biological processes (15-500 genes, child terms included, from org.At.tair.db 3.22.0) for genes bunched at either end; overlapping terms collapsed (Figure S6) |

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
  (anthocyanin) genes at one end, light-harvesting genes at the other (correlation with PC1 of 0.95 and 0.84 in
  size). The three plants at each end are all Col. PC2 (21%) follows the sampling day and leaf ageing.
- The conclusions hold when that variation is removed. With 1-3 hidden factors in the model, all 40 cold-responsive
  genes stay significant, and so do all seven flowering genes. Fold changes agree with the main analysis (rank
  correlation 0.97 or more). The main analysis keeps no hidden factors, because factors estimated from the same 23
  plants make the test less cautious.

The comparison with the published paper is in [PAPER_COMPARISON.md](PAPER_COMPARISON.md).

**Still open** (see [PLAN.md](../PLAN.md), section 16):

- what the block (isolate prefix) means, and how the 12 Col plants were grown (not in the paper).

## Figures

**[results/figures/README.md](../results/figures/README.md) explains every figure in plain language**: what it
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
| S6 | Pathway analysis: processes shifted by cold; does the Col vs Col-FRI difference survive cold? |

Figure standards (Nature artwork guidelines):

- 183 mm wide (double column; Figure 8 120 mm, Figure S2 89 mm), shown at the same scale on screen, Liberation Sans (same letter widths as Arial, shipped with the code) at 5-8 pt, gene names in italics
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

## Data and software

- Genome and annotation: *A. thaliana* TAIR10, [Ensembl Plants](https://plants.ensembl.org/Arabidopsis_thaliana/Info/Index) release 63
- Bacterium: *Escherichia coli* K-12 MG1655, NCBI RefSeq GCF_000005845.2
- RNA-seq: ENA PRJNA1010891; Huang, Schmitt & Runcie (2024) *New Phytologist* 242:947, doi:10.1111/nph.19680
- Tools: Snakemake (Mölder et al. 2021, *F1000Research*), SAMtools (Danecek et al. 2021, *GigaScience*),
  SeqKit (Shen et al. 2016, *PLoS ONE*), fastp (Chen et al. 2018, *Bioinformatics*), salmon (Patro et al. 2017,
  *Nature Methods*), tximport (Soneson et al. 2015, *F1000Research*), DESeq2 (Love et al. 2014, *Genome Biology*), RUVr residual factors (Risso et al. 2014, *Nature Biotechnology*, doi:10.1038/nbt.2931),
  fgsea (Korotkevich et al., *bioRxiv*, doi:10.1101/060012) with GO annotation from Bioconductor's org.At.tair.db,
  apeglm (Zhu et al. 2019, *Bioinformatics*), MultiQC (Ewels et al. 2016, *Bioinformatics*),
  minimap2 (Li 2018, *Bioinformatics*), BCFtools (Danecek et al. 2021, *GigaScience*)
- Biology behind Figure 7: see the source list at the end of [results/figures/README.md](../results/figures/README.md)
- Colours: Okabe M. & Ito K. (2008) *Color Universal Design*; Crameri F., Shephard G. E. & Heron P. J. (2020)
  *Nature Communications* 11:5444

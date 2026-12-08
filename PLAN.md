# Arabidopsis TAIR10 genome basics: task plan

This file is the working plan and decision log, kept in the order the work was done. Later sections update
earlier ones (for example, section 13 lists GO enrichment and the genotype check as not done; both were added in
stage 3). For the current methods see [docs/METHODS.md](docs/METHODS.md).

Status: implemented and run once end to end (2026-12-08). See [README.md](README.md) for how to use it.

## 1. The task (from the course slides)

The task came from an exercise in the Codanics bioinformatics course by Dr Aammar Tufail ("First Linux look at
the TAIR10 genome"); it is summarised
here in our own words.

1. Create the conda environment (`00_install.sh`).
2. Download the TAIR10 genome and GFF3 from Ensembl Plants (`01_download_reference.sh`).
3. Make a table: chromosome, length, GC% (include Mt and Pt).
4. Count protein-coding genes per chromosome.
5. Find gene AT5G10140 (FLC) in the GFF3: how many exons does its first transcript have?

Submit: one table and 3 sentences comparing nuclear, chloroplast and mitochondrial GC% with a bacterial genome.

The slide's commands (`02_explore_genome.sh`):

```bash
samtools faidx ref/genome.fa; cut -f1,2 ref/genome.fa.fai            # names and lengths
seqkit fx2tab -n -g -l ref/genome.fa                                 # GC% per chromosome
awk '$3=="gene"' ref/genes.gff3 | grep -c 'biotype=protein_coding'   # protein-coding genes
awk '$3=="gene"{print $1}' ref/genes.gff3 | sort | uniq -c           # genes per chromosome
```

The third image shows the NCBI RefSeq copy of the same genome (`GCF_000001735.4_TAIR10.1`). It names
chromosomes `NC_003070.9` and so on, so we use Ensembl, as the task asks.

## 2. Decisions

| Question | Decision |
| --- | --- |
| Workflow engine | Snakemake, one rule per step, one Python module per job |
| Bacterium for comparison | *E. coli* K-12 MG1655 (RefSeq GCF_000005845.2), the standard reference strain |
| Figure | GC% and gene counts, Nature artwork rules, Okabe-Ito colour-blind-safe palette (validated) |
| Data release | Ensembl Plants release 63 (current on 2026-12-08), pinned in `config/config.yaml` |
| GC% definition | (G+C)/(A+C+G+T); N excluded. seqkit uses the same definition |
| "First transcript" | Lowest isoform number (`AT5G10140.1`) |

## 3. What we changed compared with the slide commands

| Slide | Problem | Fix |
| --- | --- | --- |
| Command 4 | Counts all genes, not protein-coding ones | Filter on `biotype` and group by chromosome |
| Command 3 | `grep` matches text anywhere on the line | Parse column 9 into fields |
| Download | No release pinned, no integrity check | Pinned release, checksums verified |
| FLC | Answered by reading the file | Script with a stated rule |
| Whole | No tests, no record of versions | pytest, cross-checks, lock file, `run_info.txt` |

## 4. Prior art

- Snakemake workflow catalog and best-practice layout: config-driven, `workflow/rules/*.smk`.
- nf-core: pinned environments plus lock files for exact rebuilds.
- Biostars thread on per-chromosome GC%: seqkit or seqtk, or a short script. We use both and compare.
- No public repository was found that does this exact task end to end with tests.

## 5. Checklist

Setup

- [x] Pin Ensembl release and file names in `config/config.yaml`
- [x] `environment.yml` with pinned versions; `install.sh` writes `environment.lock.txt`
- [x] `install.sh` checks for conda, creates or updates the environment, prints tool versions
- [x] `.gitignore` for data and results

Analysis

- [x] Download with checksum verification (Ensembl BSD sum, NCBI MD5)
- [x] Chromosome table: length, GC%, N count, compartment
- [x] Protein-coding genes per chromosome
- [x] FLC first-transcript exons, plus all transcripts for context
- [x] Compartment GC% vs *E. coli*; `SUBMISSION.md` with summary sentences
- [x] Figure (PDF, SVG, PNG, TIFF), source data and plain-language legend

Quality

- [x] Unit tests on hand-made files (17 tests)
- [x] Cross-checks against samtools, seqkit and awk; the run stops on any mismatch
- [x] `run_info.txt` with date, checksums and tool versions
- [x] Code changes rerun only the affected steps
- [ ] Fresh-machine test: clone, `./install.sh --from-lock`, `make run`, compare outputs
- [ ] Put the project under git so `run_info.txt` records the commit

Documentation

- [x] README in plain language: glossary, quick start, steps, outputs, troubleshooting
- [x] Figure legend with a plain-language explanation

## 6. Open items

1. If your earlier bacterial analysis used a different species, change `bacterium` in `config/config.yaml` and rerun.

---

## Stage 2: RNA-seq expression analysis (plan, 2026-12-08)

## 7. Question

How do the FRI gene and winter cold (vernalisation) change gene activity in Arabidopsis leaves, and does
FLC behave as expected (switched on by FRI, switched off by cold)?

## 8. Data

BioProject PRJNA1010891 (Runcie lab, UC Davis; New Phytologist 2024). Leaf RNA-seq, Illumina HiSeq X Ten,
paired-end, 24 samples, 5.8-10.5 M read pairs each, about 16 GB in total. Metadata from the ENA BioSample records:

| Group | Genotype | Treatment | n |
| --- | --- | --- | --- |
| Col_NV | Col (non-functional FRI) | not vernalised | 12 |
| FRI_NV | Col-FRI | not vernalised | 6 |
| FRI_V | Col-FRI | vernalised | 6 |

Blocks: the isolate prefix (1_, 2_, 3_) marks 3 growth blocks. Sampling dates: 2013-11-08 and 2013-11-12.

Contrasts:

1. FRI effect: FRI_NV vs Col_NV
2. Vernalisation effect: FRI_V vs FRI_NV

## 9. Method (community standard, as in nf-core/rnaseq)

| Step | Tool | Why |
| --- | --- | --- |
| Sample sheet | ENA API, saved as `config/samples.tsv` | Metadata and MD5 checksums under version control |
| Download | curl from ENA, MD5 verified | Same as stage 1 |
| Read QC, trimming | fastp | Fast, one tool for adapters, quality and QC reports |
| Quantification | salmon, selective alignment with the genome as decoy | Accurate, fast, standard |
| Transcriptome | Ensembl Plants r63 cDNA plus ncRNA | Same release as stage 1 |
| QC summary | MultiQC | One report for all samples |
| Import | tximport (gene-level counts with length offsets) | Recommended input for DESeq2 |
| Differential expression | DESeq2, design `~ block + group`, apeglm fold-change shrinkage | Gold standard; block accounts for growth batches |
| Thresholds | FDR (padj) < 0.05 and abs(log2FC) > 1 | Common, stated up front |
| Enrichment (stretch) | GO terms via goatools | Explains what the changed genes do |

Tool environments: one conda environment per tool group (`workflow/envs/*.yaml`), run with
`snakemake --sdm conda`, so R and Python packages never conflict. Every environment is pinned.

## 10. Figures

Every figure ships with a plain-language explanation in `results/figures/README.md` (generated, numbers filled in).

| Figure | Content | Colour |
| --- | --- | --- |
| 1 | Genome GC% and gene counts (stage 1) | Okabe-Ito |
| 2 | Read QC: read pairs per sample, % mapped | Okabe-Ito by group |
| 3 | PCA of samples and sample-to-sample distance heatmap | Okabe-Ito; Crameri *batlow*/*lajolla* sequential |
| 4 | Volcano plots for both contrasts, FLC labelled | grey + two diverging poles |
| 5 | FLC (and FT, SOC1) expression per group, every sample shown | Okabe-Ito |
| 6 | Heatmap of top DE genes (z-scores) | Crameri *vik* diverging |

Colour: categorical colours validated with the colour-blind checker; continuous scales from Crameri's
scientific colour maps (perceptually uniform, readable with colour blindness and in greyscale).

## 11. Documentation

- `docs/workflow.svg` and `.png`: workflow diagram from `snakemake --rulegraph`, shown in the README
- `results/figures/README.md`: one section per figure: what it shows, how to read it, what it means
- README: new stage-2 section in the same plain style

## 12. Checks

- MD5 of every FASTQ against ENA
- Mapping rate per sample; warn below 70%
- Positive control: FLC must be higher in FRI_NV than Col_NV, and lower in FRI_V than FRI_NV.
  The workflow reports it either way, but does not hide a failure.
- Tests for new Python modules on small example tables

## 13. Changes after independent review

| Review point | Decision |
| --- | --- |
| Sampling date unbalanced (Col_NV 9/3, FRI groups 3/3) | Model `~ block + date + group`; show date in the PCA |
| Meaning of the isolate prefix not confirmed (paper is paywalled) | Treat prefix as growth cohort ("block"), state this as an assumption in `samples.tsv` and the README. Repeated suffixes (1B6, 2D6) occur in different cohorts, so they are read as tray positions, not the same plant |
| apeglm needs `coef`, not `contrast` | For each contrast, relevel to its reference and refit the Wald test |
| abs(LFC) > 1 filter has no defined FDR | Call genes with `lfcThreshold = 1, altHypothesis = "greaterAbs"`; shrunken LFC only for ranking and plots |
| Strandedness matters (COOLAIR overlaps FLC) | salmon `-l A`; library type per sample saved and shown in the QC table (later: all samples counted as `IU`, see METHODS) |
| No Col_V group | Add contrast 3, FRI_V vs Col_NV. The text states that the vernalisation effect is measured in the FRI background only |
| FRI introgression | Flag genes within 1 Mb of FRI (AT4G00650) in the DE tables as "near FRI" |
| salmon settings | `--gcBias --seqBias`; tx2gene from cDNA/ncRNA headers; `countsFromAbundance = "no"` |
| Positive control | FLC only; FT and SOC1 shown but not tested |
| Environments | Two tool environments (CLI, R), pinned with Snakemake pin files (later: four, adding genotype and gsea) |
| Disk | Trimmed reads marked temporary |
| Mapping rate | Warn below 80%; report decoy fraction |
| Figures | One sequential map (batlow), symmetric limits for vik, n per group, MA and dispersion plots as supplementary |
| Not done (documented) | Genotype check for the *fri* deletion; GO enrichment (both done later, in stage 3) |

## 14. Checklist (stage 2)

- [x] Review this plan (independent reviewer)
- [x] Sample sheet with MD5s (`config/samples.tsv`, built by `python -m arabi samplesheet`)
- [x] Per-tool conda environments (`workflow/envs/`), pinned by `install.sh`
- [x] Download, fastp, salmon index, salmon quant, MultiQC
- [x] tximport + DESeq2 (R script, one job)
- [x] Figures 2-6, S1-S2 and generated `results/figures/README.md`
- [x] Workflow diagram in README (`make diagram`)
- [x] Tests on synthetic results (26 tests in total)
- [x] Full run on the real data, FLC positive control (passed; Col_NV_10 flagged as possibly mislabelled, kept by default)
- [x] install.sh step 5 tested: pin files written, pinned environments identical to the first build

Change during the build: EBI served the FASTQ files at about 60 KB/s from this network, which would have
taken about 10 hours. Reads now come from the NCBI SRA mirror on AWS (about 27 MB/s), validated with
`vdb-validate` and checked against the read counts in the sample sheet. The EBI route is kept
(`fastq_source: ena`).

---

# Stage 3: audit and plan for a complete biological story

## 15. Audit: does the story add up?

**What holds.** The core flowering switch behaves as textbook biology predicts, measured as median
normalised counts (Col / Col-FRI / vernalised Col-FRI):

| Gene | Role | Col | Col-FRI | Vernalised Col-FRI | Reading |
| --- | --- | --- | --- | --- | --- |
| FLC | flowering brake | 3 | 294 | 5 | FRI turns it on (46x), cold turns it off (78x) |
| FT | "flower now" signal | 61 | 14 | 109 | falls when FLC is high, rises above Col after cold |
| SOC1 | flowering switch | 133 | 75 | 280 | same pattern as FT |
| MAF1 (FLM), MAF3 | FLC relatives, brakes | - | - | down | cold also lowers other brakes |
| TSF, AGL19 | flowering promoters | - | - | up | cold raises promoters |

So FRI -> FLC up -> FT and SOC1 down, and vernalisation reverses it, and does more than reset FLC:
vernalised Col-FRI has the same FLC as Col but lower MAF1/MAF3 and higher FT/SOC1.

**What does not hold yet, ranked by impact.**

1. **The design is only partly understood.** The source paper (Huang, Schmitt & Runcie 2024,
   doi:10.1111/nph.19680) studies flowering *synchrony* across germination cohorts and in leaves made
   at different times. Our three-group comparison is one slice of that. The isolate prefix (1/2/3),
   used here as "block", may be the germination cohort, a biological factor. The aliases read
   "Runcie_T1_*", which suggests a first time point. The BioSample records only say "Leaf, Adult".
2. **Col_NV_10 is probably not Col.** FLC and three FRI-segment genes match Col-FRI. This is
   evidence from expression only; there is no direct genotype check yet.
3. **Hidden variation drives the main axis.** PC1 (31%) runs from light-harvesting genes (CAB1-3,
   LHB1B1, which follow the daily clock) to the anthocyanin pathway (DFR, LDOX, TT7, TT8, F3H, UF3GT)
   and ELIP1 (cold / high-light stress). Col_NV_2, 5 and 8 sit at one end and Col_NV_3 and 7 at the other. Likely
   harvest time or microclimate. It is not in the model, so it adds noise and may bias Col.
4. **Introgression contaminates the FRI effect.** 20 of 42 FRI-effect genes (any-change test) lie
   within 1 Mb of FRI. These differ because Col-FRI carries another strain's DNA there, not because of
   FRI. The 1 Mb window is a guess; the real segment edges are unknown.
5. **The 2-fold test leaves about 7 genes per comparison.** Too few for pathway analysis; regulators often
   change less than 2-fold.
6. **No pathway-level or network view.** Nothing yet links the changed genes to known FLC targets or
   flowering pathways.
7. **Unstranded reads.** FLC and its antisense COOLAIR are counted together. Cannot be fixed with this
   data; must be stated.
8. **Not benchmarked against the paper.** We have not checked our FLC/FT results against what the
   authors reported.

## 16. Plan

Each step has a check that decides whether it worked.

| # | Step | Method | Output | Check |
| --- | --- | --- | --- | --- |
| A1 | Read the paper's methods/supplement for the design (cohort, leaf, T1) | Request PDF or find data/code deposit (Dryad, GitHub of the Runcie lab) | Corrected `samples.tsv` columns | Prefix meaning confirmed or left marked as assumed |
| A2 | Genotype every sample at FRI directly | Align reads to the FRI region (bowtie2/minimap2), look for the 16-bp deletion that makes Col's FRI non-functional (Johanson et al. 2000, Science) | `qc/fri_genotype.tsv`, Supp. figure | Col samples carry the deletion, Col-FRI do not; settles Col_NV_10 |
| A3 | Map the introgressed segment from the data | Call SNPs against TAIR10 on chromosome 4 in Col-FRI reads; segment = region dense in non-Col SNPs | `introgression.bed` replaces the fixed 1 Mb window | Segment contains FRI; Col samples show no SNPs there |
| A4 | Sensitivity analysis | Re-run DESeq2 without Col_NV_10, and with hidden-factor correction (RUVSeq RUVg on empirical control genes, or sva) | Concordance table of the three runs | Core genes (FLC, FT, SOC1, MAF1, MAF3) keep direction and significance |
| A5 | "FLC-dependent" gene set | Genes up with FRI *and* down after cold (or the reverse), with vernalised Col-FRI back near Col; excludes introgression genes | `flc_dependent_genes.tsv` | FLC itself in the set; set larger than the 2-fold lists |
| A6 | Pathway analysis on all genes, not cut-offs | Ranked gene-set test (fgsea on DESeq2 Wald statistic) with GO and curated sets: FLC direct targets from ChIP-seq (Deng et al. 2011, PNAS) and flowering-time genes (FLOR-ID, Bouché et al. 2016) | Enrichment tables + dot plot | Flowering-time set enriched in the expected direction |
| A7 | Explain PC1 | Per-sample stress score (mean z of anthocyanin genes) and clock score (CAB genes) | Supp. figure | Scores line up with PC1; decide whether to add to the model |
| A8 | Benchmark against the paper | Compare our directions/fold changes for FLC, FT, SOC1 with their reported values | Short table in README | Same direction |

New figures (same style rules: Okabe-Ito groups, Crameri maps, 45° category labels, plain-language guide):

- **Figure 7, the flowering switch.** Pathway diagram FRI -> FLC -| FT/SOC1, with vernalisation, MAF genes,
  TSF and AGL19. Each arrow carries the measured fold change. This is the one-picture summary.
- **Figure 8, what cold undoes.** Each gene's FRI effect (x) against its cold effect (y). FLC-dependent
  genes fall on the diagonal running from top left to bottom right; introgression genes shown separately.
- **Figure 9, FLC versus its targets per plant.** FLC against FT and SOC1 in every sample (expect negative
  correlation).
- **Supplementary:** FRI genotype evidence (A2); introgressed segment map (A3); PC1 stress/clock scores (A7);
  enrichment dot plot (A6).

**Out of scope with this data:** separating FLC from COOLAIR (needs stranded reads); cause and effect (needs
mutants, e.g. *flc* nulls, which the paper used but are not in this data set).

## 17. Checklist (stage 3)

- [x] Category labels at 45° in every figure (numeric axes stay horizontal)
- [x] A1 design checked against the paper: dates and group sizes match; block meaning and Col plants not described
- [x] A2 FRI genotype check: Col_NV_10 carries the working FRI allele (52/52 reads); excluded from statistics
- [x] A3 introgression segment from SNPs: chr4 0.01-1.07 Mb, 735 marker sites (replaces the 1 Mb guess in the FLC-dependent set)
- [x] A4 sensitivity: 1-3 residual hidden factors; all 40 cold genes and all 7 flowering genes kept, LFC rho >= 0.97 (Col_NV_10 exclusion settled by DNA, A2)
- [x] A5 FLC-dependent gene set: FLC, FT, SOC1, TSF, AT5G10740, DIN10; AT5G01675 (lncRNA on FLC) classed separately
- [x] A6 ranked pathway analysis: fgsea on GO biological processes; cold shifts flowering brakes down (FLC, FLM, MAF2-4) and accelerators up (FT, TSF, SOC1). Curated sets (FLC ChIP targets, FLOR-ID) not added: they need third-party supplementary tables
- [x] A7 PC1 explained: light-stress axis (anthocyanin r = -0.95, light harvesting r = 0.84), not treatment; PC2 = sampling day and senescence
- [x] A8 benchmark: our cold test returns the paper's seven top genes (FLM, TSF, FLC, MAF3, SOC1, AGL19, FT) in our top eight
- [x] Figures 7-9 and S3, with plain-language text and literature sources in results/figures/README.md
- [x] Supplement for A7 (Figure S4) and A4 (Figure S5)
- [x] Supplement for A6 (Figure S6)

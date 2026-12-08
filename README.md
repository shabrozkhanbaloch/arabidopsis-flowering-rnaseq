# How FRIGIDA and winter control flowering genes in *Arabidopsis*

A reproducible workflow that takes public RNA-seq data, measures which genes the *FRIGIDA* (*FRI*) gene and a
simulated winter switch on or off, checks every sample, and reproduces the published result with one command.

## Why

Many plants flower only after a winter. In *Arabidopsis thaliana* this depends on two genes: *FRI* switches on
*FLC*, a gene that blocks flowering, and a long cold spell switches *FLC* off again. Plants without a working *FRI*
(the lab strain Col) flower without winter.

This project tests that model on leaf RNA-seq from
[Huang, Schmitt & Runcie (2024), *New Phytologist*](https://doi.org/10.1111/nph.19680) (data:
[PRJNA1010891](https://www.ncbi.nlm.nih.gov/bioproject/1010891)). The 24 samples come from three groups:
Col, Col with a working *FRI* (Col-FRI), and Col-FRI after six weeks at 4 °C (vernalised).

## Key results

### 1. *FRI* raises *FLC* about 100-fold; winter lowers it about 66-fold and releases the flowering genes

![Flowering pathway with measured changes](results/figures/figure7_flowering_pathway.png)

Each box is a gene. The left cell is the effect of *FRI*, the right cell the effect of cold (brown = up,
blue = down). *FLC*'s targets *FT*, *TSF* and *SOC1* go down with *FRI* and up after winter, as expected for genes
that *FLC* holds back. Cold also lowers two other flowering brakes (*FLM*, *MAF3*) and raises *AGL19*, changes
that *FRI* alone does not cause.

### 2. The effect is clear in every single plant

![FLC, FT, SOC1 and FRI in every plant](results/figures/figure5_marker_genes.png)

Each dot is one plant. *FLC* (a) is high only in Col-FRI before winter; *FT* (b) and *SOC1* (c) show the mirror
image. *FRI* itself (d) is equally active in all groups: the Col version is made but does not work.

### 3. One sample was mislabelled, and its own reads prove it

![Genotype of each plant from its RNA-seq reads](results/figures/figureS3_genotype.png)

RNA-seq reads also carry the DNA spelling of each gene. Sample Col_NV_10 is labelled Col but carries the working
*FRI* spelling in 52 of 52 reads (a), like every Col-FRI plant. It is left out of the statistics. Panel b shows the
stretch of chromosome 4 (0.01-1.07 Mb) that Col-FRI inherited along with *FRI*.

### 4. The results hold up

![Sensitivity to hidden variation](results/figures/figureS5_sensitivity.png)

The largest difference between plants is light stress, not treatment (Figure S4). Removing it with 1-3 hidden
factors keeps all 40 cold-responsive genes and all seven flowering genes (b); fold changes agree with the main
analysis (rank correlation ≥ 0.97).

### 5. Same answer as the paper, with different tools

The paper lists seven top genes for the effect of winter. Our analysis (salmon + DESeq2 instead of
TopHat + limma-voom) finds the same seven in its top eight:

| Gene | *FLM* | *TSF* | *FLC* | *MAF3* | *SOC1* | *AGL19* | *FT* |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Paper rank | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| Our rank | 1 | 6 | 2 | 4 | 8 | 5 | 3 |
| Change with cold | 15× down | 13× up | 66× down | 10× down | 3.9× up | 6.7× up | 8.2× up |

Details, and where the public records differ from the paper: [docs/PAPER_COMPARISON.md](docs/PAPER_COMPARISON.md).

## What the workflow does

![Workflow](docs/workflow.png)

1. **Download and verify** the TAIR10 genome, gene annotation and the 24 RNA-seq samples (checksums for every file).
2. **Genome basics** (stage 1): chromosome sizes, GC content and gene counts, compared with *E. coli* and
   cross-checked with standard tools.
3. **RNA-seq** (stage 2): trim reads (fastp), count them per gene (salmon, tximport), test for changes (DESeq2).
4. **Checks and story** (stage 3): genotype each plant from its reads (minimap2, bcftools), find the genes *FLC*
   controls, test robustness, draw the figures.

Every figure is explained in plain language in [results/figures/README.md](results/figures/README.md).

## How to reproduce

You need Linux and [Miniforge](https://github.com/conda-forge/miniforge#install) (conda/mamba). Everything else
is installed for you.

```bash
git clone <this repository> && cd arabidopsis-flowering-rnaseq
./install.sh                  # one-time setup, pinned versions (10-20 min)
conda activate arabidopsis
make test                     # 32 self-tests, under a minute
make run CORES=16             # downloads the data and runs every step
```

Tested on 16 cores and 125 GB RAM: the full run took 2 to 3 hours and about 40 GB of disk (31 GB of it
raw reads). Only want the genome part? Set `rnaseq: enabled: false` in `config/config.yaml`: about 50 MB and a
few minutes.

All outputs land in `results/`; the figures in `results/figures/`. Settings, outputs and troubleshooting:
[docs/USAGE.md](docs/USAGE.md).

### What makes it reproducible

- **Pinned software**: one environment file plus an exact lock file; every RNA-seq step runs in its own
  pinned environment (`workflow/envs/*.pin.txt`).
- **Verified data**: every download is checked against its published checksum and read count.
- **One command**: Snakemake reruns only what changed, including steps whose code changed.
- **Tested**: unit tests on tiny example files; cross-checks against standard tools in every run.
- **Logged**: tool versions and file checksums in `results/run_info.txt`; fixed random seeds.
- **Byte-identical reruns**: figures carry no timestamps, so rerunning on the same data gives the same files.

## More

| Document | Contents |
| --- | --- |
| [results/figures/README.md](results/figures/README.md) | Every figure (1-9, S1-S5) explained, with the numbers |
| [docs/METHODS.md](docs/METHODS.md) | Methods, statistics, checks and limits |
| [docs/PAPER_COMPARISON.md](docs/PAPER_COMPARISON.md) | Comparison with the published paper |
| [docs/USAGE.md](docs/USAGE.md) | Outputs, key terms, settings, project layout, troubleshooting |
| [PLAN.md](PLAN.md) | Plan, decisions and checklist |

## Data and citation

Data: Huang P-K, Schmitt J, Runcie DE (2024) Exploring the molecular regulation of vernalization-induced flowering
synchrony in *Arabidopsis*. *New Phytologist* 242:947-959. [doi:10.1111/nph.19680](https://doi.org/10.1111/nph.19680).
Reference genome: TAIR10 (Ensembl Plants). Tools and their citations: [docs/METHODS.md](docs/METHODS.md#data-and-software).

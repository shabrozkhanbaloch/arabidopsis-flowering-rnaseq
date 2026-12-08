# How FRIGIDA and winter control flowering genes in *Arabidopsis*

[![tests](https://github.com/shabrozkhanbaloch/arabidopsis-flowering-rnaseq/actions/workflows/tests.yml/badge.svg)](https://github.com/shabrozkhanbaloch/arabidopsis-flowering-rnaseq/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

A reproducible workflow that rebuilds a published plant RNA-seq analysis from the raw reads, with one command.

## About this project

This project starts from public sequencing data and ends with the published biological result, with every step
scripted, pinned and tested. It began as a first look at the *Arabidopsis* genome and grew into a full RNA-seq
study: it measures which genes the *FRIGIDA* gene and a simulated winter switch on or off, checks every sample's
identity from its own DNA, compares the results with the published paper, and tests whether the conclusions hold.
It is built to show what a complete, reproducible bioinformatics analysis looks like.

| | |
| --- | --- |
| **Question** | How do *FRI* and winter cold control flowering genes? |
| **Data** | 24 leaf RNA-seq samples, *Arabidopsis thaliana* ([PRJNA1010891](https://www.ncbi.nlm.nih.gov/bioproject/1010891)) |
| **Design** | Col (11 plants), Col-FRI (6), Col-FRI vernalised (6); one mislabelled Col sample left out (result 4) |
| **Tools** | Snakemake, fastp, salmon, DESeq2, fgsea, minimap2, bcftools, Python |
| **Main finding** | Winter undoes the effect of *FRI* through *FLC* alone: 6 of about 17,000 genes follow this pattern |
| **Reproduce** | `./install.sh`, `conda activate arabidopsis`, `make run CORES=16`: 2 to 3 hours on 16 cores ([guide](docs/REPRODUCE.md)) |

## Why

Many plants flower only after a winter. In *Arabidopsis* this depends on three things:

- ***FRI*** (*FRIGIDA*) switches on *FLC*. The lab strain Col carries a broken copy.
- ***FLC*** (*FLOWERING LOCUS C*) blocks flowering by holding back the genes that start it (*FT*, *SOC1*, *TSF*).
- **Vernalisation**, a long cold spell, switches *FLC* off for good, so the plant can flower in spring.

The data come from [Huang, Schmitt & Runcie (2024), *New Phytologist*](https://doi.org/10.1111/nph.19680):
leaves of Col, Col with a working *FRI* (Col-FRI), and Col-FRI after six weeks at 4 °C (vernalised).

## Key results

### 1. *FRI* raises *FLC* about 100-fold; winter lowers it about 66-fold and releases the flowering genes

![Flowering pathway with measured changes](results/figures/figure7_flowering_pathway.png)

Each box is a gene. The left cell is the effect of *FRI*, the right cell the effect of cold (brown = up,
blue = down). *FLC*'s targets *FT*, *TSF* and *SOC1* go down with *FRI* and up after winter. Cold also lowers two
other flowering brakes (*FLM*, *MAF3*) and raises *AGL19*, changes that *FRI* alone does not cause.

### 2. What winter undoes is *FLC* and its targets, nothing else

<p align="center"><img src="results/figures/figure8_fri_vs_cold.png" width="66%" alt="Effect of FRI against effect of cold for every gene"></p>

Each dot is a gene: left to right is the effect of *FRI*, bottom to top the effect of cold. Genes that winter
puts back sit on the dashed diagonal. Of about 17,000 genes, only six do: *FLC* (bottom right) and five genes that
move the opposite way, including its known targets *FT*, *TSF* and *SOC1* (top left). Winter does not reset the
leaf; it undoes *FRI*'s effect through *FLC*.

A pathway test across all genes, told nothing about flowering, points the same way (Figure S6): among the
processes that shift most after cold are the flowering brakes going down (*FLC*, *FLM*, *MAF2-4*) and the
flowering accelerators going up (*FT*, *TSF*, *SOC1*).

### 3. The effect is clear in every single plant

![FLC, FT, SOC1 and FRI in every plant](results/figures/figure5_marker_genes.png)

Each dot is one plant. *FLC* (a) is high only in Col-FRI before winter; *FT* (b) and *SOC1* (c) show the mirror
image. *FRI* itself (d) is equally active in all groups: the Col version is made but does not work.

### 4. One sample was mislabelled, and its own reads prove it

![Genotype of each plant from its RNA-seq reads](results/figures/figureS3_genotype.png)

RNA-seq reads also carry the DNA spelling of each gene. Sample Col_NV_10 is labelled Col but carries the working
*FRI* spelling in 52 of 52 reads (a), like every Col-FRI plant, so it is left out of the statistics. Panel b shows
the stretch of chromosome 4 (0.01-1.07 Mb) that Col-FRI inherited along with *FRI*.

### 5. The results hold up

![Sensitivity to hidden variation](results/figures/figureS5_sensitivity.png)

The largest difference between plants is light stress, not treatment (Figure S4). Removing it with 1-3 hidden
factors keeps all 40 cold-responsive genes and all seven flowering genes (b); fold changes agree with the main
analysis (rank correlation ≥ 0.97).

### 6. Same answer as the paper, with different tools

The paper lists seven top genes for the effect of winter. This analysis (salmon + DESeq2 instead of
TopHat + limma-voom) finds the same seven in its top eight:

| Gene | *FLM* | *TSF* | *FLC* | *MAF3* | *SOC1* | *AGL19* | *FT* |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Paper rank | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| Our rank | 1 | 6 | 2 | 4 | 8 | 5 | 3 |
| Change with cold | 15× down | 13× up | 66× down | 10× down | 3.9× up | 6.7× up | 8.2× up |

Details, and where the public records differ from the paper: [docs/PAPER_COMPARISON.md](docs/PAPER_COMPARISON.md).

### More figures

<details>
<summary><b>Genes that change between groups</b> (volcano plots)</summary>

![Volcano plots](results/figures/figure4_volcano.png)

Each dot is a gene: left and right is the size of the change, up is how sure we are. Coloured dots change more
than 2-fold with confidence. Only 7 or 8 genes do in each comparison, and *FLC* is the top hit for both *FRI* and
cold. Most other strong hits in (a) and (c) lie in the stretch of DNA that Col-FRI inherited with *FRI* (result 4).
</details>

<details>
<summary><b>Which biological processes shift</b> (pathway analysis)</summary>

![Pathway analysis](results/figures/figureS6_pathways.png)

(a) The main processes that shift after cold; flowering ones in bold. (b) Col-FRI and Col differ in hundreds of
processes (more protein synthesis, less stress signalling in Col-FRI). After cold, 99% of them still shift the
same way, so this difference is most likely not an *FLC* effect. See Limits.
</details>

<details>
<summary><b>Which plants look alike</b> (PCA and sample distances)</summary>

![Sample similarity](results/figures/figure3_sample_similarity.png)

Plants close together have similar gene activity. The groups overlap, because the biggest differences between
plants are light stress and sampling day (Figure S4), not treatment.
</details>

<details>
<summary><b>Genome basics</b> (stage 1: GC content and genes per chromosome)</summary>

![Genome basics](results/figures/figure1_gc_and_genes.png)

The five nuclear chromosomes are 36% G or C; the mitochondrion is higher (44.8%) and *E. coli* higher still
(50.8%). The nuclear chromosomes carry 27,420 protein-coding genes; the mitochondrion and chloroplast about 100 each.
</details>

All figures (1-9, S1-S6) are explained in plain language in [results/figures/README.md](results/figures/README.md).

## What the workflow does

![Workflow](docs/workflow.png)

1. **Download and verify** the TAIR10 genome, gene annotation and the 24 RNA-seq samples (checksums for every file).
2. **Genome basics** (stage 1): chromosome sizes, GC content and gene counts, compared with *E. coli* and
   cross-checked with standard tools.
3. **RNA-seq** (stage 2): trim reads (fastp), count them per gene (salmon, tximport), test for changes (DESeq2).
   Model `~ block + date + group` (plant batch, most likely a tray; sampling day; treatment). A gene "changes" when the test says, at a
   false discovery rate below 5%, that it changes more than 2-fold.
4. **Checks and story** (stage 3): genotype each plant from its reads (minimap2, bcftools), find the genes *FLC*
   controls, test robustness and pathways (fgsea), draw the figures.

## How to reproduce

You need Linux and [Miniforge](https://github.com/conda-forge/miniforge#install) (conda/mamba). Everything else
is installed for you.

```bash
git clone https://github.com/shabrozkhanbaloch/arabidopsis-flowering-rnaseq.git
cd arabidopsis-flowering-rnaseq
./install.sh                  # one-time setup, pinned versions (10-20 min)
conda activate arabidopsis
make test                     # 35 self-tests, under a minute
make run CORES=16             # downloads the data and runs every step
```

Tested on 16 cores and 125 GB RAM: the full run took 2 to 3 hours and about 40 GB of disk (31 GB of it
raw reads). Only want the genome part? Set `rnaseq: enabled: false` in `config/config.yaml`: about 50 MB and a
few minutes. All outputs land in `results/`.

**Step-by-step guide from an empty computer** (what is installed, what is downloaded, how to check you got the
same results): [docs/REPRODUCE.md](docs/REPRODUCE.md). Settings and troubleshooting: [docs/USAGE.md](docs/USAGE.md).

### What makes it reproducible

- **Pinned software**: one environment file plus an exact lock file; every RNA-seq step runs in its own
  pinned environment (`workflow/envs/*.pin.txt`).
- **Verified data**: every download is checked against its published checksum and read count.
- **One command**: Snakemake reruns only what changed, including steps whose code changed.
- **Tested**: self-tests run on GitHub on every push; cross-checks against standard tools in every run.
- **Byte-identical reruns**: fixed random seeds, no timestamps or machine details in output files, and a font
  shipped with the code, so the same data gives the same files.
- **Logged**: tool versions and file checksums in `results/run_info.txt`.

## Limits

- **No vernalised Col group**, so the effect of cold is measured only in plants that carry *FRI*.
- **The Col plants are not described in the paper.** They differ from Col-FRI in hundreds of processes that cold
  leaves in place (Figure S6), so comparisons with Col carry that extra difference.
- **One leaf per plant.** The paper's main question, how leaves formed before and after winter differ, needs
  several leaves per plant and is not addressed here.
- **Unstranded reads** cannot separate *FLC* from *COOLAIR*, the antisense message made from the same DNA.
- **Association, not proof.** Cause and effect needs mutants, which are not in this data set.

## More

| Document | Contents |
| --- | --- |
| [docs/REPRODUCE.md](docs/REPRODUCE.md) | Reproduce everything from zero: commands, data, software, checks |
| [results/figures/README.md](results/figures/README.md) | Every figure explained, with the numbers |
| [docs/METHODS.md](docs/METHODS.md) | Methods, statistics, checks and limits |
| [docs/PAPER_COMPARISON.md](docs/PAPER_COMPARISON.md) | Comparison with the published paper |
| [docs/USAGE.md](docs/USAGE.md) | Outputs, key terms, settings, project layout, troubleshooting |
| [PLAN.md](PLAN.md) | Plan, decisions and checklist |

## Author

**Shabroz Khan Baloch** · [GitHub](https://github.com/shabrozkhanbaloch) · [Website](https://shabrozkhanbaloch.github.io/)

## Acknowledgements

Special thanks to **Dr Aammar Tufail** and **Codanics**. This project began as an exercise in their
bioinformatics course ([docs/COURSE_NOTES.md](docs/COURSE_NOTES.md)).

## Citation and licence

To cite this workflow, use GitHub's "Cite this repository" button ([CITATION.cff](CITATION.cff)). For the data,
cite Huang P-K, Schmitt J, Runcie DE (2024) *New Phytologist* 242:947-959,
[doi:10.1111/nph.19680](https://doi.org/10.1111/nph.19680). Tool citations: [docs/METHODS.md](docs/METHODS.md#data-and-software).
Code under the [MIT licence](LICENSE).

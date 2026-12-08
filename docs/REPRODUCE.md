# Reproduce everything from zero

This guide takes you from an empty Linux computer to every result and figure in this repository: what to
install, which commands to run, what data are downloaded, and how to check that you got the same answer.

Back to the [README](../README.md). Settings and troubleshooting: [USAGE.md](USAGE.md).

## The short version

```bash
# 1. Conda package manager (skip if you already have conda or mamba)
curl -L -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash "Miniforge3-$(uname)-$(uname -m).sh" -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/bin/activate"

# 2. Code
git clone https://github.com/shabrozkhanbaloch/arabidopsis-flowering-rnaseq.git
cd arabidopsis-flowering-rnaseq

# 3. Software (one time)
./install.sh
conda activate arabidopsis

# 4. Check, then run
make test
make run CORES=16

# 5. Compare with the published results
git status --short results/
```

The rest of this page explains each step.

## What you need

| | Tested on | Notes |
| --- | --- | --- |
| Operating system | Linux x86-64 | macOS and Windows are not supported (some tools exist only for Linux) |
| CPU cores | 16 | Fewer cores work, just more slowly (`CORES=4`) |
| Memory | 125 GB | Smaller machines have not been tested |
| Free disk | about 40 GB | 31 GB reads, 4.6 GB software, 3 GB results, 0.2 GB genome indexes |
| Internet | needed for steps 1, 2, 3 and 5 | About 31 GB is downloaded |
| Time | 2-3 hours on 16 cores | Plus 10-20 minutes for the one-time software install |

No administrator rights are needed: everything is installed in your home folder and the project folder.

## Step 1. Install conda (Miniforge)

The project uses conda to install fixed versions of every tool. If `conda --version` or `mamba --version` already
works, skip this step. Otherwise:

```bash
curl -L -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash "Miniforge3-$(uname)-$(uname -m).sh" -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/bin/activate"
conda init bash        # optional: makes conda available in every new terminal
```

## Step 2. Get the code

```bash
git clone https://github.com/shabrozkhanbaloch/arabidopsis-flowering-rnaseq.git
cd arabidopsis-flowering-rnaseq
```

The files in `results/` were made with the code of the same commit. To reproduce an older version, check it out
first: `git checkout <commit>` (list them with `git log --oneline`).

## Step 3. Install the software

```bash
./install.sh
conda activate arabidopsis
```

`install.sh` builds five separate environments, each with fixed versions:

| Environment | Used for | Main tools |
| --- | --- | --- |
| `arabidopsis` (main) | the workflow itself, genome steps, figures | Python 3.12, Snakemake 9.27, samtools 1.25, seqkit 2.14, pandas, matplotlib |
| `rnaseq_cli` | downloading, trimming and counting reads | sra-tools 3.4.1, fastp 1.4.0, salmon 2.12.0, MultiQC 1.35 |
| `deseq2` | statistics | R 4.5.3, DESeq2 1.50.2, tximport 1.38.2, apeglm 1.32.0 |
| `genotype` | checking each plant's DNA from its reads | minimap2 2.31, samtools 1.25, bcftools 1.25 |
| `gsea` | pathway analysis | R 4.5.3, fgsea 1.36.2, org.At.tair.db 3.22.0, GO.db 3.22.0 |

How the versions stay fixed:

- `environment.yml` and `workflow/envs/*.yaml` name a version for every main tool.
- `environment.lock.txt` and `workflow/envs/*.linux-64.pin.txt` list every package, including all dependencies,
  by exact download address and checksum. Snakemake uses the pin files automatically.
- For a package-for-package copy of the main environment, use `./install.sh --from-lock`. Plain `./install.sh`
  never changes the lock file that comes with the repository.

Only want the genome part (stage 1)? Use `./install.sh --genome-only` and set `rnaseq: enabled: false` in
`config/config.yaml`. That needs about 50 MB of data and a few minutes.

## Step 4. Check the installation

```bash
make test        # 35 self-tests on small built-in examples, under a minute
make dry-run     # lists every step without running anything
```

If the tests pass, the software works. From a clean start, the dry run lists 159 jobs.

## Step 5. Run the analysis

```bash
make run CORES=16
```

This one command downloads the data, checks it, and runs every step. Snakemake runs steps in parallel and skips
steps that are already done, so if the run stops (lost connection, power cut), run the same command again and it
continues where it stopped. If it says the folder is locked, run `snakemake --unlock` first.

### What is downloaded

| Data | From | Size | How it is checked |
| --- | --- | --- | --- |
| *Arabidopsis* genome TAIR10 (FASTA) | Ensembl Plants release 63 | 36 MB | Ensembl `CHECKSUMS` file |
| Gene annotation (GFF3) | Ensembl Plants release 63 | 10 MB | Ensembl `CHECKSUMS` file |
| Transcript sequences (cDNA, ncRNA) | Ensembl Plants release 63 | 22 MB | Ensembl `CHECKSUMS` file |
| *E. coli* K-12 genome (for comparison) | NCBI RefSeq GCF_000005845.2 | 1.4 MB | NCBI `md5checksums.txt` |
| 24 RNA-seq samples (paired reads) | NCBI SRA, AWS open-data mirror; project PRJNA1010891 | 31 GB | `vdb-validate`, then read count against `config/samples.tsv` |

All addresses are in `config/config.yaml` and `config/samples.tsv`. The genome release is fixed (63), so the
input cannot change silently. If the AWS mirror is slow from your network, set `fastq_source: ena` in the config
to download the same reads as gzipped FASTQ from EBI, checked against EBI's MD5 checksums.

### What runs, in order

1. **Download and verify** all files above.
2. **Stage 1, genome:** chromosome sizes, GC content, gene counts, comparison with *E. coli*. Each number is
   cross-checked against a standard tool (seqkit, samtools, awk); the run stops if they disagree.
3. **Stage 2, RNA-seq:** trim reads (fastp), count reads per transcript (salmon, against the transcripts plus the
   genome as a decoy), sum per gene (tximport), test for changes (DESeq2). Sample `Col_NV_10` is left out of the
   statistics (`exclude_samples` in the config) because its own reads show it is mislabelled.
4. **Stage 3, checks and story:** genotype every plant from its reads, find the genes that follow *FLC*, repeat
   the tests with hidden factors removed, pathway analysis, all figures, and the plain-language figure guide.

The diagram in the README shows every step and how the steps connect.

### Where the results are

| Folder | Contents |
| --- | --- |
| `results/figures/` | every figure as PDF, SVG and PNG, its plotted numbers (`*_source_data.tsv`; S1 and S2 use the DESeq2 tables), and `README.md` explaining each one |
| `results/rnaseq/deseq2/` | test results per comparison, normalised counts |
| `results/rnaseq/` | QC, genotype, sensitivity, pathway and FLC-dependent gene tables |
| `results/run_info.txt` | date, git commit, tool versions and file checksums of this run |
| `logs/` | one log per step |

## Step 6. Check that you got the same results

The repository already contains the results of the reference run, so your run overwrites them and git shows any
difference:

```bash
git status --short results/
```

**Expected:** only `results/run_info.txt` is listed. It records the date and commit of your run, so it always
changes. Every figure (PDF, SVG, PNG) and every table should be byte-for-byte the same.

This was tested on the reference machine: rerunning every step, from trimming the reads to drawing the figures,
gave identical files. Random steps use fixed seeds, steps that could run in a random order run in a fixed order,
and figure files carry no dates. On a different computer, the same pinned software should give the same files,
but this has not been tested; if a table differs only in the last decimal places, that is a rounding difference
between processors, not a different result.

To see what changed in a table: `git diff results/<file>`. To compare the main numbers by eye:

| Result | Expected | Where |
| --- | --- | --- |
| Genes tested | 17,026 | `results/rnaseq/deseq2/summary.tsv` |
| *FLC*, Col-FRI vs Col | log2 fold change 6.71 (about 105-fold up) | `results/rnaseq/deseq2/FRI_effect.tsv` |
| *FLC*, after cold | log2 fold change -6.04 (about 66-fold down) | `results/rnaseq/deseq2/vernalisation_effect.tsv` |
| Genes changing more than 2-fold | 7 (FRI), 8 (cold), 8 (vernalised Col-FRI vs Col) | `results/rnaseq/deseq2/summary.tsv` |
| Genes changed by cold (any size) | 40 | `results/rnaseq/sensitivity/summary.tsv`, 0 hidden factors |
| Genes that winter puts back through *FLC* | 6 | `results/rnaseq/flc_dependent_genes.tsv` |
| Mislabelled sample | Col_NV_10: working *FRI* allele in 52 of 52 reads | `results/rnaseq/genotype/genotype_report.txt` |
| Processes shifting (pathway test) | 539 (FRI), 50 (cold), 610 (vernalised Col-FRI vs Col) of 1,581 | `results/rnaseq/pathways_report.txt` |
| Positive control | `POSITIVE CONTROL PASSED` | `results/rnaseq/qc/positive_control.txt` |

## Every command in one place

| Command | What it does |
| --- | --- |
| `./install.sh` | install all software (one time) |
| `./install.sh --from-lock` | rebuild the main environment exactly from the lock file |
| `./install.sh --genome-only` | install only what stage 1 needs |
| `conda activate arabidopsis` | enter the environment (in every new terminal) |
| `make test` | run the self-tests |
| `make dry-run` | list the steps without running them |
| `make run CORES=16` | run everything |
| `snakemake --unlock` | clear the lock after an interrupted run |
| `make diagram` | redraw the workflow diagram |
| `make clean` | delete results and logs (keeps downloads and installed tools; `git checkout results/` restores the published results) |
| `make clean-all` | also delete the downloads |

Problems not covered here: see [Troubleshooting in USAGE.md](USAGE.md#troubleshooting).

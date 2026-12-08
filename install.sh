#!/usr/bin/env bash
# =============================================================================
# install.sh: set up everything this project needs, in one command.
#
#   ./install.sh               create (or update) the conda environment from environment.yml
#   ./install.sh --from-lock   rebuild the exact environment from environment.lock.txt
#   ./install.sh --genome-only skip the RNA-seq tool environments (stage 1 only)
#   ./install.sh --write-lock  also rewrite environment.lock.txt from the new environment (maintainers only)
#   ./install.sh --help
#
# Steps:
#   1. find a conda-style package manager (mamba, micromamba or conda)
#   2. create or update an isolated environment called "arabidopsis"
#   3. with --write-lock: rewrite environment.lock.txt (exact package list); otherwise the
#      lock file that comes with the repository is left untouched
#   4. print the version of every tool, so you can see it worked
#   5. build the RNA-seq tool environments (salmon, fastp, DESeq2, ...) and pin
#      their exact packages in workflow/envs/*.linux-64.pin.txt
# =============================================================================
set -euo pipefail   # stop on the first error, on unset variables, and on failed pipes

ENV_NAME="arabidopsis"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"   # folder this script lives in
ENV_FILE="$HERE/environment.yml"
LOCK_FILE="$HERE/environment.lock.txt"
FROM_LOCK=0
WRITE_LOCK=0
TOOLS=1

say()  { printf '\033[1;32m==>\033[0m %s\n' "$*"; }              # green progress message
fail() { printf '\033[1;31mERROR:\033[0m %s\n' "$*" >&2; exit 1; }  # red error, then stop

for arg in "$@"; do
  case "$arg" in
    --from-lock)   FROM_LOCK=1 ;;
    --genome-only) TOOLS=0 ;;
    --write-lock)  WRITE_LOCK=1 ;;
    -h|--help)     sed -n '2,19p' "$0"; exit 0 ;;   # print the header comment above
    *)             fail "unknown option '$arg' (try --help)" ;;
  esac
done

[[ "$(uname -s)" == "Linux" ]] || say "Warning: tested on Linux only; continuing anyway."

# 1. Package manager: prefer the faster solvers if present ---------------------
if   command -v mamba      >/dev/null 2>&1; then PM=mamba
elif command -v micromamba >/dev/null 2>&1; then PM=micromamba
elif command -v conda      >/dev/null 2>&1; then PM=conda
else
  fail "No conda/mamba found. Install Miniforge first:
       https://github.com/conda-forge/miniforge#install
       then open a new terminal and run ./install.sh again."
fi
say "Using package manager: $PM"

# True if an environment with our name already exists.
env_exists() { "$PM" env list 2>/dev/null | awk '{print $1}' | grep -qx "$ENV_NAME"; }

# 2. Create or update the environment ------------------------------------------
# Some conda versions reject -y for "env create/update", hence the fallback after ||.
if [[ $FROM_LOCK -eq 1 ]]; then
  [[ -f "$LOCK_FILE" ]] || fail "$LOCK_FILE not found; run ./install.sh without --from-lock first."
  say "Rebuilding '$ENV_NAME' exactly from $(basename "$LOCK_FILE")"
  if env_exists; then "$PM" env remove -y -n "$ENV_NAME"; fi
  "$PM" create -y -n "$ENV_NAME" --file "$LOCK_FILE"
elif env_exists; then
  say "Environment '$ENV_NAME' exists; updating it to match environment.yml"
  "$PM" env update -y -n "$ENV_NAME" -f "$ENV_FILE" --prune 2>/dev/null \
    || "$PM" env update -n "$ENV_NAME" -f "$ENV_FILE" --prune
else
  say "Creating environment '$ENV_NAME' from environment.yml (a few minutes the first time)"
  "$PM" env create -y -n "$ENV_NAME" -f "$ENV_FILE" 2>/dev/null \
    || "$PM" env create -n "$ENV_NAME" -f "$ENV_FILE"
fi

# Run a command inside the environment without activating it.
run() { "$PM" run -n "$ENV_NAME" "$@"; }

# 3. Lock file: exact URLs + MD5 of every package that was installed -----------
# conda (not mamba) writes the "@EXPLICIT" header that makes these lists re-installable.
if command -v conda >/dev/null 2>&1; then LISTER=conda; else LISTER="$PM"; fi
if [[ $WRITE_LOCK -eq 1 && $FROM_LOCK -eq 0 ]]; then
  say "Writing exact package list to $(basename "$LOCK_FILE")"
  "$LISTER" list -n "$ENV_NAME" --explicit --md5 > "$LOCK_FILE"
  grep -q '^@EXPLICIT' "$LOCK_FILE" || fail "lock file is missing the @EXPLICIT header"
fi

# 4. Verify that every tool starts --------------------------------------------
say "Checking tools"
run snakemake --version            | sed 's/^/    snakemake /'
run samtools --version | head -1   | sed 's/^/    /'
run seqkit version                 | sed 's/^/    /'
run python -c "import sys, pandas, matplotlib, yaml; print('    python', sys.version.split()[0], '| pandas', pandas.__version__, '| matplotlib', matplotlib.__version__)"

# 5. RNA-seq tool environments ----------------------------------------------------
# Snakemake builds one environment per workflow/envs/*.yaml. The first build
# writes a pin file (exact package URLs + MD5) next to each YAML; later builds
# use the pin file, so every machine gets identical tool versions.
if [[ $TOOLS -eq 1 ]]; then
  cd "$HERE"
  say "Building RNA-seq tool environments (salmon, fastp, MultiQC, R/DESeq2); this can take a while"
  run snakemake --sdm conda --conda-create-envs-only --cores 1 --quiet
  for yaml in workflow/envs/*.yaml; do
    pin="${yaml%.yaml}.linux-64.pin.txt"
    [[ -f "$pin" ]] && continue
    # Snakemake lists "<env file> [container] <location>"; the last column is the env folder.
    prefix=$(run snakemake --sdm conda --list-conda-envs 2>/dev/null | awk -v f="$yaml" '$1 ~ f"$" {print $NF}' | tail -1)
    [[ -n "$prefix" && -d "$prefix" ]] || fail "could not find the built environment for $yaml"
    "${LISTER:-conda}" list -p "$prefix" --explicit --md5 > "$pin"
    say "Pinned $(grep -c '^http' "$pin") packages in $pin"
  done
  # Environments are rebuilt from the pins (identical versions, separate folders).
  run snakemake --sdm conda --conda-create-envs-only --cores 1 --quiet
fi

say "Done. Next:"
cat <<EOF
    conda activate $ENV_NAME
    make test        # quick self-test on tiny example files (under a minute)
    make run CORES=16  # full analysis: downloads ~31 GB of reads (~50 MB if rnaseq is disabled), 2-3 hours
EOF

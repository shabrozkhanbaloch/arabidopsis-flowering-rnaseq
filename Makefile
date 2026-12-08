# Short-cuts. Run inside the activated environment (conda activate arabidopsis).
CORES ?= 4

.PHONY: help install test run dry-run diagram clean clean-all

help:
	@echo "make install    create the conda environment (./install.sh)"
	@echo "make test       unit tests on tiny example files"
	@echo "make dry-run    show what the workflow would do"
	@echo "make run        run the whole analysis (CORES=$(CORES))"
	@echo "make diagram    draw the workflow as docs/workflow.svg and .png"
	@echo "make clean      delete results/ and logs/ (keeps downloads and installed tools)"
	@echo "make clean-all  also delete downloaded data"

install:
	./install.sh

test:
	python -m pytest -q

dry-run:
	snakemake -n --cores $(CORES)

run:
	snakemake --sdm conda --cores $(CORES) --printshellcmds

diagram:
	snakemake --rulegraph --nolock | PYTHONPATH=src python -m arabi diagram --out docs/workflow

# results/ is part of the repository: restore the published results with "git checkout results/".
# The installed tool environments in .snakemake/conda are kept, so they are not rebuilt.
clean:
	rm -rf results logs
	find .snakemake -mindepth 1 -maxdepth 1 ! -name conda -exec rm -rf {} + 2>/dev/null || true

clean-all: clean
	rm -rf ref resources

# Short-cuts. Run inside the activated environment (conda activate arabidopsis).
CORES ?= 4

.PHONY: help install test run run-genome dry-run diagram clean clean-all

help:
	@echo "make install    create the conda environment (./install.sh)"
	@echo "make test       unit tests on tiny example files"
	@echo "make dry-run    show what the workflow would do"
	@echo "make run        run the whole analysis (CORES=$(CORES))"
	@echo "make diagram    draw the workflow as docs/workflow.svg and .png"
	@echo "make clean      delete results/ and logs/ (keeps downloads)"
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

clean:
	rm -rf results logs .snakemake

clean-all: clean
	rm -rf ref resources

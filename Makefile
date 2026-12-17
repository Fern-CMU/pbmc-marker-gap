PYTHON ?= python3
export PYTHONPATH := $(CURDIR)/src
export PYTHONDONTWRITEBYTECODE := 1
.PHONY: verify analyze test

verify: test analyze
	"$(PYTHON)" scripts/verify.py

analyze:
	"$(PYTHON)" -m marker_gap.analysis
	"$(PYTHON)" -m marker_gap.figure
	"$(PYTHON)" -m marker_gap.report

test:
	"$(PYTHON)" -m unittest discover -s tests

.PHONY: reproduce
reproduce: test
	HOME="$(CURDIR)/.cache/home" XDG_CACHE_HOME="$(CURDIR)/.cache" "$(PYTHON)" -m snakemake --cores 2
	"$(PYTHON)" scripts/verify.py

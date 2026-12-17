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

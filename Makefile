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

# Reuse a local matrix with make audit SOURCE=/path/to/filtered.h5.
SOURCE ?= build/filtered.h5
.PHONY: audit
audit: verify
	@if [ ! -f "$(SOURCE)" ]; then \
		test "$(SOURCE)" = build/filtered.h5 || { echo "Missing local source file"; exit 1; }; \
		url=$$("$(PYTHON)" -c 'import json; print(json.load(open("data/source.json"))["url"])') && \
		curl -fLsS --retry 2 --max-time 180 "$$url" -o build/source.partial && \
		mv build/source.partial build/filtered.h5; \
	fi
	"$(PYTHON)" scripts/extract.py --source "$(SOURCE)"
	"$(PYTHON)" scripts/audit.py --source "$(SOURCE)"

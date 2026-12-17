"""Run with Python 3.12 and the hash-locked Snakemake environment."""
import sys

PYTHON = sys.executable
PACKAGE = "src/marker_gap/"
TABLES = ["build/markers.tsv", "build/sensitivity.tsv", "build/cohort.json"]
PLOT_INPUT = ["build/sensitivity.tsv", "build/cohort.json",
              PACKAGE + "__init__.py", PACKAGE + "figure.py"]


rule all:
    input:
        TABLES, "build/overview.svg", "build/explore.html"


rule analyze:
    input:
        "data/cells.tsv", "data/SHA256SUMS", "data/source.json",
        "config/panel.tsv", "config/analysis.json",
        [PACKAGE + name + ".py" for name in ("__init__", "inputs", "ranks", "analysis")]
    output:
        TABLES
    shell:
        "PYTHONPATH=src {PYTHON:q} -m marker_gap.analysis"


rule plot:
    input:
        PLOT_INPUT
    output:
        "build/overview.svg"
    shell:
        "PYTHONPATH=src {PYTHON:q} -m marker_gap.figure"


rule explore:
    input:
        PLOT_INPUT, PACKAGE + "report.py", "data/source.json"
    output:
        "build/explore.html"
    shell:
        "PYTHONPATH=src {PYTHON:q} -m marker_gap.report"

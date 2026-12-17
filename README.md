# PBMC Marker Gap

**When a cell ranks high for a surface antibody tag, how often is the matching RNA undetected?**

Among the 787 cells with the highest CD14 tag counts, only **15 (1.9%)** had no detected CD14 RNA. Applying the same ranking rule to CD19 gave **477 of 787 (60.6%)** with no detected CD19 RNA. The two groups were selected separately. Both came from one donor.

[中文说明](README.zh-CN.md) · [Data and attribution](data/README.md) · [Main estimates](results/markers.tsv) · [All five analyses](results/sensitivity.tsv)

![RNA nondetection in each high-tag group and in all 7,864 paired cells](results/overview.svg)

Orange dots show the fraction of cells with zero observed molecules for the matched gene in each high-tag group. Teal rings give the same fraction across **all** eligible cells, including that group. Each line compares two overlapping sets of cells.

## Does the cutoff matter?

| Target fraction by tag count | CD14, zero / selected | CD19, zero / selected |
|---|---:|---:|
| Top 5% | 7 / 394 (1.8%) | 212 / 394 (53.8%) |
| Top 10% | 15 / 787 (1.9%) | 477 / 787 (60.6%) |
| Top 20% | 32 / 1,574 (2.0%) | 1,554 / 1,866 (83.3%) |

CD14 stayed near 2%. CD19 changed substantially as the cutoff moved from 550 to 32 to 8 tag counts. At the last cutoff, ties added 293 cells beyond the target of 1,573. The group covered **23.7%** of eligible cells. This is one reason to report the actual denominator alongside the requested fraction.

Two other checks gave similar CD19 estimates to the primary analysis. Ranking by the fraction of non-control tags yielded 60.4% (475/787). Repeating the raw-count ranking after stricter cell filtering yielded 60.8% (452/744).

## Reproduce the analysis

From the repository root, use Python 3.9+ and Make. The bundled extract supports a fully offline run with the Python standard library.

~~~sh
make verify
~~~

This checks the inputs, runs the tests, rebuilds the analysis and compares all five outputs with the [reference results](results/). Open **build/explore.html** in a browser and switch the ranking or filter above the chart. The report is self-contained.

| Output under build/ | Contents |
|---|---|
| cohort.json | Cell counts, library summaries and settings |
| markers.tsv | Primary comparison for each tag and gene |
| sensitivity.tsv | Five scenarios for each of nine pairs |
| overview.svg | Main chart on a common percentage scale |
| explore.html | Interactive bilingual chart, cutoffs, ties and rank statistics |

To try a different cutoff, edit [analysis.json](config/analysis.json) and run `make analyze`. The versioned references stay fixed. Restore the settings before running `make verify` again.

### Incremental workflow

The [Snakefile](Snakefile) builds the tables first, then schedules the plot and report independently. The optional environment below uses Python 3.12 and Snakemake 9.27.2. Each environment is local to the project.

~~~sh
python3.12 -m venv .venv-workflow
.venv-workflow/bin/python -m pip install --require-hashes -r requirements-workflow-py312.lock
.venv-workflow/bin/python -m pip check
make reproduce PYTHON=.venv-workflow/bin/python
.venv-workflow/bin/python scripts/check_workflow.py
~~~

The last command uses a temporary workspace to verify a fresh build, an unchanged rerun, and recovery of each missing display file. [GitHub Actions](.github/workflows/reproduce.yml) checks the offline run on Python 3.11 and 3.13 and the incremental workflow on 3.12.

### Audit from the original counts

~~~sh
python3.12 -m venv .venv-audit
.venv-audit/bin/python -m pip install -r requirements-audit.txt
make audit PYTHON=.venv-audit/bin/python
~~~

The audit downloads the 10x filtered HDF5 matrix with curl. To reuse a local copy, append `SOURCE=/path/to/filtered.h5`. The extractor verifies the SHA-256 and reconstructs the bundled table byte for byte. A separate [SciPy implementation](scripts/audit.py) reads the original sparse matrix, reconstructs the cohort, and checks all 45 estimates. The same audit runs when the Actions workflow is triggered manually.

## How to read the estimates

1. **Cohort.** The [10x Genomics dataset](https://www.10xgenomics.com/datasets/10-k-pbm-cs-from-a-healthy-donor-gene-expression-and-cell-surface-protein-3-standard-3-0-0) contains 7,865 called barcodes from one healthy donor's peripheral blood mononuclear cells (PBMCs). One barcode lacked antibody counts. The remaining 7,864 had both RNA and non-control antibody-derived tag (ADT) counts. The stricter profile retained 7,411 cells with ≥500 detected genes and ≤10% mitochondrial RNA.
2. **Matching.** The [panel](config/panel.tsv) links nine antibody IDs to individual genes. The [data notes](data/README.md) explain exclusions, including isoform-specific tags. Each marker has its own ranking. All cells tied with the last of the top `ceil(n × fraction)` cells qualify. The tag-share profile divides the tag count by the sum of all 14 non-control tag counts for that cell.
3. **RNA detection.** The main outcome is the proportion with zero observed RNA unique molecular identifiers (UMIs) for the matched gene. No missing counts are imputed. A zero can reflect limited sampling. A high rank can include background signal and does not establish protein positivity.
4. **Rank agreement.** Spearman ρ uses midranks across eligible cells, comparing the tag signal with the gene's fraction of all RNA UMIs. AUC is the chance that this RNA fraction ranks a selected cell above a cell outside the group, with half credit for ties. This is an in-sample description. For CD14 the primary AUC was 0.906, compared with 0.557 for CD4.

Cell types, sequencing depth, background and doublets can affect the rankings. The filtered matrix lacks empty droplets for estimating ambient signal. These comparisons cannot establish a regulatory mechanism or quantify variation between donors.

## Data and reading

The count extract and derived data are adapted from **10x Genomics, 2018**, Cell Ranger 3.0.0, under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See the [source record](data/source.json) for the exact file and digest.

- [Stoeckius et al. (2017)](https://doi.org/10.1038/nmeth.4380) on paired epitope and transcript measurements.
- [Svensson (2020)](https://doi.org/10.1038/s41587-019-0379-5) on zeros in droplet RNA measurements.
- [Mulè et al. (2022)](https://doi.org/10.1038/s41467-022-29356-8) on background in antibody-derived counts.

# Data and attribution

[10x Genomics, 19 November 2018](https://www.10xgenomics.com/datasets/10-k-pbm-cs-from-a-healthy-donor-gene-expression-and-cell-surface-protein-3-standard-3-0-0).
*10k PBMCs from a Healthy Donor – Gene Expression with a Panel of TotalSeq™-B Antibodies*.
Cell Ranger 3.0.0, one donor, 7,865 called barcodes. The product name gives
the target cell count. The analysis uses the observed number of barcodes.
This source and the derived counts are licensed under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

The [source record](source.json) pins the filtered feature–barcode HDF5 file.
The [panel](../config/panel.tsv) pairs assay-specific antibody IDs with
the corresponding RNA symbols. The nine pairs cover direct single-gene
targets in this panel. No gene was selected by its correlation.

| Omitted tag | Reason |
|---|---|
| CD3 | Multiple chains contribute to the [complex](https://pubmed.ncbi.nlm.nih.gov/17023417/). |
| CD15 | The measured [carbohydrate epitope](https://pubmed.ncbi.nlm.nih.gov/8609406/) has no unique encoding transcript. |
| CD16 | Two related [receptor genes](https://pubmed.ncbi.nlm.nih.gov/2526846/) complicate a one-to-one comparison. |
| CD45RA and CD45RO | The gene-level matrix cannot distinguish [PTPRC isoforms](https://pubmed.ncbi.nlm.nih.gov/16172127/). |
| IgG1, IgG2a and IgG2b | Isotype controls, retained as a combined count for context. |

## What changed in the extract

[scripts/extract.py](../scripts/extract.py) reads the sparse matrix one
barcode at a time. The retained count columns are integers, with no
normalization, rounding or imputation. The unchanged barcode links both
modalities. Each tag must match the 10x antibody feature ID and name.

- **rna_umi** sums all 33,538 gene features. **genes** counts detected genes.
- **mt_umi** sums gene features whose symbols start with MT-.
- **adt_umi** sums all 17 antibody features. **igg_umi** sums the three
  isotype controls, identified from the control suffix in the feature name.
- **rna_** and **adt_** columns give counts for each matched gene and tag.

One barcode has no antibody counts. It remains in the extract and is removed
when defining the paired analysis cohort. The source is already filtered
by Cell Ranger. No signal from empty droplets was available for background
estimation. There is no explicit doublet removal in this analysis.

## Verify the original HDF5 conversion

From the repository root with Python 3.12, the optional commands below use
a fresh virtual environment and fetch the pinned 21 MiB source file.

~~~sh
python3.12 -m venv .venv-extract
.venv-extract/bin/python -m pip install -r requirements-extract.txt
.venv-extract/bin/python scripts/extract.py
~~~

Use the optional argument **--source FILE** for a local HDF5 copy. The
extractor verifies its SHA-256 and compares the rebuilt table byte for byte
without overwriting the snapshot. To write a separate copy, use **--output FILE**.

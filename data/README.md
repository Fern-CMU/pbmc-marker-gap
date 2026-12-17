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

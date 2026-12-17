"""Read the paired assay snapshot and check its identity and internal totals."""
import csv
import hashlib
import json

TOTALS = ["rna_umi", "genes", "mt_umi", "adt_umi", "igg_umi"]


def verify(root):
    expected = {"data/cells.tsv", "config/panel.tsv", "data/source.json"}
    for line in (root / "data/SHA256SUMS").read_text().splitlines():
        digest, name = line.split("  ")
        if name not in expected or hashlib.sha256((root / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Unexpected file or SHA-256 mismatch for {name}")
        expected.remove(name)
    if expected:
        raise ValueError(f"Missing checksums for {sorted(expected)}")


def settings(path):
    config = json.loads(path.read_text())
    fields = {"primary_fraction", "sensitivity_fractions", "min_detected_genes", "max_mito_fraction"}
    if set(config) != fields or not isinstance(config["sensitivity_fractions"], list):
        raise ValueError("Unexpected configuration schema")
    rates = [config["primary_fraction"], *config["sensitivity_fractions"]]
    if (len(rates) != 3 or any(type(x) not in (int, float) or not 0 < x < 1 for x in rates)
            or len(set(rates)) != len(rates)):
        raise ValueError("Specify three distinct fractions strictly between 0 and 1")
    if (type(config["min_detected_genes"]) is not int or config["min_detected_genes"] < 0
            or type(config["max_mito_fraction"]) not in (int, float)
            or not 0 <= config["max_mito_fraction"] <= 1):
        raise ValueError("Invalid quality filter")
    return config


def read_panel(path):
    with path.open() as handle:
        table = csv.DictReader(handle, delimiter="\t")
        if table.fieldnames != ["marker", "gene", "antibody_name"]:
            raise ValueError("Invalid marker table")
        rows = list(table)
    for key in ("marker", "gene", "antibody_name"):
        if not rows or not all(row[key] for row in rows) or len(set(row[key] for row in rows)) != len(rows):
            raise ValueError(f"Empty or duplicated {key}")
    return [(row["marker"], row["gene"]) for row in rows]


def read_cells(path, panel):
    columns = [key for m, g in panel for key in ("rna_" + g, "adt_" + m)]
    header = ["barcode", *TOTALS, *columns]
    cells = []
    seen = set()
    with path.open() as handle:
        table = csv.reader(handle, delimiter="\t")
        if next(table, []) != header:
            raise ValueError("Marker columns do not match the panel")
        for number, row in enumerate(table, start=2):
            if len(row) != len(header) or not row[0].strip() or row[0] in seen:
                raise ValueError(f"Invalid or repeated barcode at row {number}")
            if not all(v.isascii() and v.isdecimal() for v in row[1:]):
                raise ValueError(f"Expected nonnegative integer counts at row {number}")
            seen.add(row[0])
            cell = dict(zip(header[1:], map(int, row[1:])))
            rna, genes, mt, adt, igg = (cell[key] for key in TOTALS)
            if (genes > rna or mt > rna or sum(cell[k] for k in columns[::2]) > rna
                    or sum(cell[k] for k in columns[1::2]) + igg > adt):
                raise ValueError(f"Inconsistent library totals at row {number}")
            cells.append(cell)
    return cells


def load(root):
    verify(root)
    panel = read_panel(root / "config/panel.tsv")
    cells = read_cells(root / "data/cells.tsv", panel)
    source = json.loads((root / "data/source.json").read_text())
    if len(cells) != source["cells"]:
        raise ValueError("Barcode count differs from the source")
    return panel, cells, settings(root / "config/analysis.json")

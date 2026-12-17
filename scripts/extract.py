"""Recreate the paired marker table from the original sparse 10x HDF5 file."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
from shutil import copyfileobj
from tempfile import TemporaryDirectory
from urllib.request import urlopen

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SOURCE = json.loads((ROOT / "data/source.json").read_text())
PANEL = ROOT / "config/panel.tsv"


def extract(path, destination):
    """Read each sparse column once, preserving the original barcode order."""
    if sha256(path.read_bytes()).hexdigest() != SOURCE["sha256"]:
        raise ValueError("Unexpected source digest")
    with PANEL.open() as handle:
        pairs = list(csv.DictReader(handle, delimiter="\t"))
    with h5py.File(path) as inp:
        data = inp["matrix"]
        barcode = data["barcodes"].asstr()[:]
        ids = data["features/id"].asstr()[:]
        names = data["features/name"].asstr()[:]
        kind = data["features/feature_type"].asstr()[:]
        pointers = data["indptr"][:]
        indices, counts = data["indices"][:], data["data"][:]
    rna, tags = kind == "Gene Expression", kind == "Antibody Capture"
    if (len(barcode) != SOURCE["cells"] or len(set(barcode)) != len(barcode)
            or len(pointers) != len(barcode) + 1 or pointers[0] != 0
            or pointers[-1] != len(indices) or len(indices) != len(counts)
            or not np.all(counts > 0) or tags.sum() != 17 or not np.all(tags | rna)):
        raise ValueError("Invalid filtered feature matrix")
    mt = rna & np.array([name.startswith("MT-") for name in names])
    igg = tags & np.array(["_control_" in feature for feature in names])
    if igg.sum() != 3 or not mt.any():
        raise ValueError("Missing negative controls or mitochondrial genes")

    def one(mask, label):
        found = np.flatnonzero(mask)
        if len(found) != 1:
            raise ValueError(f"Expected exactly one feature for {label}")
        return int(found[0])

    columns = {}
    for pair in pairs:
        name, gene, ab = pair["marker"], pair["gene"], pair["antibody_name"]
        columns["rna_" + gene] = one(rna & (names == gene), gene)
        columns["adt_" + name] = one(tags & (ids == name) & (names == ab), ab)
    targets = np.zeros(len(ids), dtype=bool)
    targets[list(columns.values())] = True
    with destination.open("w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["barcode", "rna_umi", "genes", "mt_umi", "adt_umi", "igg_umi", *columns])
        for bar, start, stop in zip(barcode, pointers, pointers[1:]):
            rows, vals = indices[start:stop], counts[start:stop]
            if len(np.unique(rows)) != len(rows):
                raise ValueError(f"Duplicate feature in {bar}")
            selected = targets[rows]
            subset = dict(zip(rows[selected], vals[selected]))
            gene_rows = rna[rows]
            writer.writerow([bar, vals[gene_rows].sum(), gene_rows.sum(), vals[mt[rows]].sum(),
                             vals[tags[rows]].sum(), vals[igg[rows]].sum(),
                             *[subset.get(i, 0) for i in columns.values()]])
    print(f"{len(barcode):,} barcodes, {rna.sum():,} gene features, {tags.sum()} antibody tags")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="Use a local copy of the pinned HDF5 file")
    parser.add_argument("--output", type=Path, help="Write a new TSV instead of checking the snapshot")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        path = args.source or Path(tmp) / "filtered.h5"
        if not args.source:
            with urlopen(SOURCE["url"], timeout=120) as stream, path.open("wb") as out:
                copyfileobj(stream, out)
        result = Path(tmp) / "cells.tsv"
        extract(path, result)
        if args.output:
            with args.output.open("xb") as out:
                out.write(result.read_bytes())
        elif result.read_bytes() != (ROOT / "data/cells.tsv").read_bytes():
            raise ValueError("The extracted table differs from the bundled counts")
        else:
            print("Rebuilt the snapshot byte for byte.")


if __name__ == "__main__":
    main()

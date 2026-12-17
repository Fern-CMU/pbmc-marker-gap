"""Independently check the cohort and all marker estimates against a local 10x HDF5 file."""
import argparse
import csv
from hashlib import sha256
import json
import math
from pathlib import Path

import h5py
import numpy as np
from scipy.sparse import csc_matrix
from scipy.stats import mannwhitneyu, spearmanr

ROOT = Path(__file__).resolve().parents[1]


def estimates(signal, score, fraction):
    """Use an order statistic for selection and the Mann–Whitney U identity for AUC."""
    n = len(signal)
    target = math.ceil(n * fraction)
    cutoff = np.partition(signal, n - target)[n - target]
    hit = signal >= cutoff
    high = int(hit.sum())
    zero = int((score[hit] == 0).sum())
    zero_all = int((score == 0).sum())
    u = mannwhitneyu(score[hit], score[~hit], method="asymptotic").statistic
    return dict(fraction=fraction, n=n, cutoff=cutoff, high=high, extra_ties=high - target,
                zero=zero, zero_rate=zero / high, zero_all=zero_all, zero_all_rate=zero_all / n,
                rho=spearmanr(signal, score).statistic, auc=u / (high * (n - high)))


def check_row(row, gene, expected):
    """Allow rounding to ten significant digits for floating-point statistics only."""
    if row["gene"] != gene or set(row) != set(expected) | {"gene", "marker", "scenario"}:
        raise ValueError(f"Unexpected gene or columns for {gene}")
    for field, value in expected.items():
        actual = row[field]
        if isinstance(value, (int, np.integer)):
            ok = int(actual) == value
        else:
            ok = math.isclose(float(actual), value, rel_tol=5e-10, abs_tol=1e-15)
        if not ok:
            raise ValueError(f"{gene} {row['scenario']} {field} expected {value}, got {actual}")


def audit(source):
    """Reconstruct cell-level denominators without reading the extracted TSV."""
    metadata = json.loads((ROOT / "data/source.json").read_text())
    if sha256(source.read_bytes()).hexdigest() != metadata["sha256"]:
        raise ValueError("Unexpected HDF5 source digest")
    with h5py.File(source, "r") as h5:
        m = h5["matrix"]
        counts = csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]),
                            shape=tuple(m["shape"][:]))
        names = m["features/name"].asstr()[:]
        ids = m["features/id"].asstr()[:]
        types = m["features/feature_type"].asstr()[:]
    cfg = json.loads((ROOT / "config/analysis.json").read_text())
    with (ROOT / "config/panel.tsv").open() as handle:
        panel = list(csv.DictReader(handle, delimiter="\t"))
    genes = types == "Gene Expression"
    tags = types == "Antibody Capture"
    controls = np.isin(ids, ["IgG1", "IgG2a", "IgG2b"])
    rna = np.asarray(counts[genes].sum(axis=0)).ravel()
    total = np.asarray(counts[tags].sum(axis=0)).ravel()
    adt = np.asarray(counts[tags & ~controls].sum(axis=0)).ravel()
    mt = np.asarray(counts[genes & np.char.startswith(names.astype(str), "MT-")].sum(axis=0)).ravel()
    paired = (rna > 0) & (adt > 0)
    qc = paired & (counts[genes].getnnz(axis=0) >= cfg["min_detected_genes"])
    qc &= mt <= cfg["max_mito_fraction"] * rna
    expected = dict(source_cells=len(rna), paired_cells=int(paired.sum()), excluded=int((~paired).sum()),
                    qc_cells=int(qc.sum()), pairs=len(panel), median_rna_umi=np.median(rna[paired]),
                    median_adt_umi=np.median(total[paired]), settings=cfg)
    if json.loads((ROOT / "build/cohort.json").read_text()) != expected:
        raise ValueError(f"Cohort mismatch, expected {expected}")

    with (ROOT / "build/sensitivity.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    indexed = {(r["marker"], r["scenario"]): r for r in rows}
    main = cfg["primary_fraction"]
    small, large = sorted(cfg["sensitivity_fractions"])
    fractions = dict(primary=main, smaller=small, larger=large, relative=main, qc=main)
    if len(indexed) != len(rows) or len(rows) != len(fractions) * len(panel):
        raise ValueError("Unexpected or duplicated marker comparisons")
    for pair in panel:
        marker, gene = pair["marker"], pair["gene"]
        rna_index, = np.flatnonzero(genes & (names == gene))
        tag_index, = np.flatnonzero(tags & (ids == marker) & (names == pair["antibody_name"]))
        transcript, antibody = counts[[rna_index, tag_index]].toarray()
        for label, fraction in fractions.items():
            mask = qc if label == "qc" else paired
            score = transcript[mask] / rna[mask]
            signal = antibody[mask] / adt[mask] if label == "relative" else antibody[mask]
            check_row(indexed[marker, label], gene, estimates(signal, score, fraction))
    print(f"Verified cohort and {len(rows)} comparisons directly from the source HDF5.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True, help="Local 10x filtered HDF5 matrix")
    audit(parser.parse_args().source)

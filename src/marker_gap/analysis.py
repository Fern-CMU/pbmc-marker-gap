"""Compare observed RNA counts in high-tag cells with the full paired cohort."""
import csv
import json
import math
from pathlib import Path
from statistics import median

from .inputs import load
from .ranks import auc, high_mask, spearman

ROOT = Path(__file__).resolve().parents[2]


def cohorts(cells, cfg):
    """Define eligibility once, before selecting a marker's upper tail."""
    paired = [c for c in cells if c["rna_umi"] > 0 and c["adt_umi"] > c["igg_umi"]]
    strict = [c for c in paired if c["genes"] >= cfg["min_detected_genes"]
              and c["mt_umi"] / c["rna_umi"] <= cfg["max_mito_fraction"]]
    if min(len(paired), len(strict)) < 2:
        raise ValueError("Need at least two paired cells per quality profile")
    return paired, strict


def measure(cells, marker, gene, fraction, scenario):
    """High is a within-sample rank. It has no calibrated positivity threshold."""
    raw = [c["rna_" + gene] for c in cells]
    score = [x / c["rna_umi"] for x, c in zip(raw, cells)]
    signal = [c["adt_" + marker] for c in cells]
    if scenario == "relative":
        signal = [y / (c["adt_umi"] - c["igg_umi"]) for y, c in zip(signal, cells)]
    selected, cutoff = high_mask(signal, fraction)
    if not cutoff or all(selected):
        raise ValueError(f"{marker} has no interpretable upper tail for {scenario}")
    high = sum(selected)
    zero = sum(keep and x == 0 for keep, x in zip(selected, raw))
    return dict(marker=marker, gene=gene, scenario=scenario, fraction=fraction,
                n=len(cells), cutoff=cutoff, high=high, extra_ties=high - math.ceil(len(cells)*fraction),
                zero=zero, zero_rate=zero/high, zero_all=raw.count(0),
                zero_all_rate=raw.count(0)/len(cells), rho=spearman(signal, score),
                auc=auc(score, selected))


def analyze(panel, cells, cfg):
    paired, strict = cohorts(cells, cfg)
    main = cfg["primary_fraction"]
    first, second = sorted(cfg["sensitivity_fractions"])
    profiles = [("primary", paired, main), ("smaller", paired, first), ("larger", paired, second),
                ("relative", paired, main), ("qc", strict, main)]
    rows = [measure(group, m, g, f, label)
            for m, g in panel for label, group, f in profiles]
    qc = dict(source_cells=len(cells), paired_cells=len(paired), excluded=len(cells)-len(paired),
              qc_cells=len(strict), pairs=len(panel), median_rna_umi=median(c["rna_umi"] for c in paired),
              median_adt_umi=median(c["adt_umi"] for c in paired), settings=cfg)
    return rows, qc


def write_table(path, rows):
    """Round only for serialization. Exact numerators and denominators are retained."""
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: ("NA" if v is None else f"{v:.10g}" if isinstance(v, float) else v)
                             for k, v in row.items()})


def run(root=ROOT):
    rows, qc = analyze(*load(root))
    out = root / "build"
    out.mkdir(exist_ok=True)
    write_table(out / "markers.tsv", [r for r in rows if r["scenario"] == "primary"])
    write_table(out / "sensitivity.tsv", rows)
    (out / "cohort.json").write_text(json.dumps(qc, indent=2, allow_nan=False) + "\n")
    print(f"{qc['paired_cells']:,} paired cells, {qc['pairs']} markers, {len(rows)} comparisons")


if __name__ == "__main__":
    run()

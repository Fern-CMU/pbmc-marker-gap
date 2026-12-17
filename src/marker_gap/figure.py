"""Accessible SVG for the matched RNA and tag comparison, with no plotting dependencies."""
from html import escape
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
INK = "#142e40"
MUTED = "#476175"
TEAL = "#00766c"
ORANGE = "#aa410f"
LINE = "#d8e4e8"
BG = "#f1f6f7"


def percent(fraction):
    """Avoid rounding a custom target such as 7.5% to a whole percent."""
    return f"{100 * fraction:g}%"


def profile_names(cfg):
    low, high = sorted(cfg["sensitivity_fractions"])
    f = cfg["primary_fraction"]
    return {"smaller": f"Top {percent(low)}", "primary": f"Top {percent(f)}", "larger": f"Top {percent(high)}",
            "relative": "By tag share", "qc": "Stricter QC"}


def read_results(folder):
    with (folder / "sensitivity.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    qc = json.loads((folder / "cohort.json").read_text())
    order = [r["marker"] for r in sorted(rows, key=lambda r: float(r["zero_rate"]))
             if r["scenario"] == "primary"]
    groups = {name: {r["marker"]: r for r in rows if r["scenario"] == name}
              for name in profile_names(qc["settings"])}
    if len(rows) != len(groups) * qc["pairs"] or any(set(group) != set(order) or
            len(group) != qc["pairs"] for group in groups.values()):
        raise ValueError("All profiles must contain exactly the same marker pairs")
    return {k: [v[m] for m in order] for k, v in groups.items()}, qc


def draw(rows, qc):
    """Retain the primary ordering and a fixed 0–100% axis across scenarios."""
    cfg = qc["settings"]
    scenario = rows[0]["scenario"]
    f, n = float(rows[0]["fraction"]), int(rows[0]["n"])
    criterion = "share of non-control tags" if scenario == "relative" else "raw antibody tag count"
    subtitle = f"Top {percent(f)} by {criterion} for each marker, including cutoff ties."
    if scenario == "qc":
        subtitle += f"  ≥ {cfg['min_detected_genes']} genes and ≤ {percent(cfg['max_mito_fraction'])} mitochondrial RNA."
    height = 323 + 58*len(rows)
    title = "How often is RNA undetected in cells with high tag counts?"
    if scenario == "relative":
        title = "How often is RNA undetected in cells with high tag share?"
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1220 {height}" '
             f'width="1220" height="{height}" role="img" aria-labelledby="{scenario}-title {scenario}-desc">',
             f'<title id="{scenario}-title">{title}</title>',
             f'<desc id="{scenario}-desc">{escape(subtitle)} The two dots show the percentage of cells with '
             'zero observed RNA for each matched gene in the high-tag group and in all eligible cells.</desc>',
             '<rect width="100%" height="100%" fill="white"/>',
             '<g font-family="Arial, Helvetica, sans-serif">']

    def text(x, y, value, size=17, color=INK, weight=400, anchor="start"):
        parts.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" '
                     f'font-weight="{weight}" fill="{color}">{escape(str(value))}</text>')

    def line(a, b, x, y, color=LINE, width=1):
        parts.append(f'<line x1="{a}" y1="{b}" x2="{x}" y2="{y}" stroke="{color}" stroke-width="{width}"/>')

    def point(x, y, high):
        fill, edge = (ORANGE, ORANGE) if high else ("white", TEAL)
        parts.append(f'<circle cx="{x}" cy="{y}" r="6.5" fill="{fill}" stroke="{edge}" stroke-width="3"/>')

    text(42, 42, "PBMC MARKER GAP    /    10x GENOMICS", 16, TEAL, 700)
    text(1178, 42, f"1 DONOR    /    {n:,} CELLS    /    {len(rows)} MARKERS", 16, MUTED, 700, "end")
    text(40, 95, title, 36, INK, 700)
    text(42, 131, subtitle, 19, MUTED)
    point(51, 176, True)
    text(70, 182, "High-tag group", 18, ORANGE, 700)
    point(266, 176, False)
    text(285, 182, "All eligible cells", 18, TEAL, 700)
    text(1178, 182, "Percentage with zero RNA counts", 18, MUTED, anchor="end")
    for x, label, align in [(42, "TAG", "start"), (140, "GENE", "start"),
                            (933, "HIGH", "end"), (1020, "ALL", "end"), (1178, "ZERO / HIGH", "end")]:
        text(x, 233, label, 15, MUTED, 700, align)
    start, span = 265, 566
    bottom = 246 + len(rows)*58
    for i in range(len(rows)):
        if i % 2 == 0:
            parts.append(f'<rect x="28" y="{246+i*58}" width="1164" height="58" rx="6" fill="{BG}"/>')
    for tick in (0, 25, 50, 75, 100):
        x = start + tick*span/100
        text(x, 233, f"{tick}%", 15, MUTED, 400, "middle")
        line(x, 246, x, bottom)
    for i, r in enumerate(rows):
        y = 275 + i*58
        high, all_cells = float(r["zero_rate"]), float(r["zero_all_rate"])
        xh, xa = round(start + span*high, 3), round(start + span*all_cells, 3)
        text(42, y+7, r["marker"], 21, INK, 700)
        text(140, y+7, r["gene"], 18, MUTED)
        line(xh, y, xa, y, "#8eaab3", 3)
        point(xa, y, False)
        point(xh, y, True)
        text(933, y+7, f"{high:.1%}", 20, ORANGE, 700, "end")
        text(1020, y+7, f"{all_cells:.1%}", 19, TEAL, 400, "end")
        text(1178, y+7, f"{int(r['zero']):,} / {int(r['high']):,}", 18, INK, 400, "end")
    text(42, bottom+35, "Each gene is compared within the same sample. High-tag groups are nested within all eligible cells.", 17, MUTED)
    text(42, bottom+61, "A zero means no RNA molecule was observed. The tag threshold is relative and can include background signal.", 17, MUTED)
    return "\n".join(parts + ["</g>", "</svg>", ""])


def main():
    out = ROOT / "build"
    groups, qc = read_results(out)
    (out / "overview.svg").write_text(draw(groups["primary"], qc), encoding="utf-8")


if __name__ == "__main__":
    main()

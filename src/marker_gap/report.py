"""Build a self-contained bilingual report. Radio controls work without scripting."""
from html import escape
import json

from .figure import ROOT, draw, profile_names, read_results

STYLE = """
*{box-sizing:border-box}body{margin:0;background:#edf4f5;color:#142e40;font:16px/1.55 system-ui,sans-serif}
main{max-width:1120px;margin:auto;padding:2.6rem 1.1rem}h1,h2,p{margin:0 0 .65rem}
h1{letter-spacing:-.035em;line-height:1.2;font-size:clamp(2rem,4vw,3.2rem)}
h2{font-size:1.15rem}header p,footer,.note{color:#476175}small{font-size:.85rem}
b,a{color:#00766c}header{margin-bottom:1.4rem}fieldset{border:0;padding:0;margin:0;min-width:0}
legend{font-size:.91rem;font-weight:650;padding:0;margin-bottom:.5rem}
input{position:absolute;clip-path:inset(50%);width:1px;height:1px}
label{display:inline-block;cursor:pointer;border:1px solid #b8cdd0;font-weight:600;background:#fff;
border-radius:7px;padding:.48rem .95rem;margin:0 .26rem .52rem 0;font-size:.93rem}
input:checked + label{color:white;background:#00685e;border-color:#00685e}
input:focus-visible + label{outline:3px solid #c3440d;outline-offset:2px}
section{display:none;margin:.55rem 0 1rem;background:white;border-radius:12px;overflow:hidden}
.scroll{overflow-x:auto}svg{width:100%;min-width:800px;height:auto;display:block}
.key{display:flex;flex-wrap:wrap;gap:1.3rem;padding:1rem 3.4%;background:#e3f1ef;align-items:center}
.key strong{font-size:1.45rem;color:#9a390e;letter-spacing:-.025em;padding-left:.35rem}
.key span{white-space:nowrap}
article{padding:1.3rem 3.4%;border-top:1px solid #dde7ea}
table{border-collapse:collapse;font-variant-numeric:tabular-nums;white-space:nowrap;width:100%}
th,td{text-align:right;padding:.55rem .7rem}th:first-child,td:first-child{text-align:left}
thead th{font-size:.86rem;font-weight:600;color:#476175}tbody tr:nth-child(odd){background:#f1f6f7}
tbody tr:hover{background:#fff1df}td:nth-child(3){color:#aa410f;font-weight:650}
.note,footer{font-size:.92rem;margin-top:.8rem}footer{padding:0 .2rem}a{text-underline-offset:3px}
@media print{body{background:white}main{padding:0}label,legend,input{display:none}svg{min-width:0}
article{break-before:page}table{font-size:.8rem}th,td,thead th{font-size:.75rem;padding:.3rem}}
"""


def table(rows):
    """Show the realized fraction and extra members at a tied threshold."""
    headings = ["Tag / 标签", "Cutoff / 门槛", "Zero / High<br>未检出 / 入组", "High %<br>实际入组率",
                "Extra ties<br>并列多入组", "Spearman ρ", "AUC"]
    html = ['<table><thead><tr>', *[f'<th scope="col">{h}</th>' for h in headings], '</tr></thead><tbody>']
    for row in rows:
        cutoff = float(row["cutoff"])
        threshold = f"{cutoff:.4%}" if row["scenario"] == "relative" else f"{cutoff:,.0f}"
        high = int(row["high"])
        metrics = ["NA" if row[k] == "NA" else f"{float(row[k]):.3f}" for k in ("rho", "auc")]
        fields = [threshold, f'{int(row["zero"]):,} / {high:,}', f'{high/int(row["n"]):.1%}',
                  f'{int(row["extra_ties"]):,}', *metrics]
        html.append(f'<tr><th scope="row">{escape(row["marker"])}</th>' +
                    ''.join(f'<td>{x}</td>' for x in fields) + '</tr>')
    return ''.join(html) + '</tbody></table>'


def render(groups, cohort, source):
    """Keep identical scales, marker order and denominators visible in all views."""
    labels = profile_names(cohort["settings"])
    labels["relative"] += " / 标签占比"
    labels["qc"] += " / 严格质控"
    controls, panels, styles = [], [], [STYLE]
    for key, label in labels.items():
        rows = groups[key]
        checked = " checked" if key == "primary" else ""
        controls.append(f'<input type="radio" name="profile" id="view-{key}" aria-controls="panel-{key}"{checked}>'
                        f'<label for="view-{key}">{label}</label>')
        styles.append(f'#view-{key}:checked ~ #panel-{key} {{display:block}}')
        highlights = "".join(
            f'<span>{r["marker"]}<strong>{float(r["zero_rate"]):.1%}</strong></span>'
            for r in rows if r["marker"] in {"CD14", "CD19"})
        panels.append(f"""<section id="panel-{key}" aria-label="{label}">
<div class="key"><b>Undetected RNA in high-tag cells / 高标签组 RNA 未检出率</b>{highlights}</div>
<div class="scroll" tabindex="0">{draw(rows, cohort)}</div>
<article><h2>{label} · {int(rows[0]["n"]):,} eligible cells / 纳入细胞</h2>
<div class="scroll" tabindex="0">{table(rows)}</div>
<p class="note">All cells tied at the cutoff enter the group. Extra ties count cells beyond the target size.
<br>门槛处并列的细胞全部纳入。“并列多入组”表示超出目标数量的细胞数。</p></article></section>""")
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>PBMC Marker Gap · 单细胞 RNA 与表面标志物</title>
<style>{''.join(styles)}</style></head>
<body><main><header>
<p><b>10x GENOMICS　/　SINGLE-CELL DATA　/　1 DONOR</b></p>
<h1>PBMC Marker Gap</h1>
<h2 lang="zh">抗体标签读数靠前的细胞中，有多少未检出对应的 RNA？</h2>
<p>Compare zero RNA counts in each marker’s high-tag group (orange) with all eligible cells (teal).
<br>橙点是每个标志物高标签组的 RNA 未检出率，绿圈是包含该组在内的全部合格细胞的未检出率。</p>
</header><fieldset><legend>Choose a ranking or quality filter / 切换分组方式或质控条件</legend>
{''.join(controls)}{''.join(panels)}</fieldset>
<footer>
<h2>Reading the results / 如何解读</h2>
<p>Each marker has its own ranking. Tag share divides the marker count by all non-control tag counts in that cell.
Stricter QC repeats the ranking after filtering by gene detection and mitochondrial RNA.
<br>每个标志物单独排名。标签占比以该细胞全部非对照标签计数为分母。严格质控先按检出基因数和线粒体 RNA 占比过滤，再重新排名。</p>
<p>Spearman ρ compares the tag signal with the gene’s share of RNA counts. AUC measures how often this RNA share
ranks a high-tag cell above a remaining cell, giving half credit for ties.
<br>ρ 衡量标签信号与基因 RNA 占比的秩相关。AUC 表示从组内、组外各取一个细胞时，组内 RNA 占比更高的概率，并列按一半计。</p>
<p><b>One donor / 一名供者</b> · Missing RNA counts can reflect sampling. A high tag rank can include background signal.
<br>RNA 零计数可能与抽样有关，不能证明基因没有表达。标签排名靠前也可能包含背景信号。</p>
<p>Derived counts and comparisons / 数据来源与再分析 ·
<a href="{escape(source["landing_page"])}">10x Genomics, {escape(source["study"])}</a>
· <a href="{escape(source["license"])}">CC BY 4.0</a></p></footer>
</main></body></html>
"""


def main():
    folder = ROOT / "build"
    groups, cohort = read_results(folder)
    source = json.loads((ROOT / "data/source.json").read_text())
    (folder / "explore.html").write_text(render(groups, cohort, source), encoding="utf-8")


if __name__ == "__main__":
    main()

"""Check the report against the tables, including tied ranks and profile switching."""
from html.parser import HTMLParser
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree

from marker_gap.analysis import analyze, write_table
from marker_gap.figure import ROOT, draw, read_results
from marker_gap.inputs import load
from marker_gap.report import render


class Structure(HTMLParser):
    def __init__(self):
        super().__init__()
        self.tags = []

    def handle_starttag(self, tag, attrs):
        self.tags.append((tag, dict(attrs)))


class ReportTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rows, cohort = analyze(*load(ROOT))
        with TemporaryDirectory() as directory:
            out = Path(directory)
            write_table(out / "sensitivity.tsv", rows)
            (out / "cohort.json").write_text(json.dumps(cohort))
            cls.groups, cls.qc = read_results(out)
        cls.page = render(cls.groups, cls.qc, json.loads((ROOT / "data/source.json").read_text()))

    def test_controls_match_the_five_panels(self):
        parser = Structure()
        parser.feed(self.page)
        ids = [a['id'] for _, a in parser.tags if 'id' in a]
        self.assertEqual(len(ids), len(set(ids)))
        controls = [a for t, a in parser.tags if t == 'input']
        self.assertEqual([a['id'] for a in controls if 'checked' in a], ['view-primary'])
        self.assertEqual(len(controls), 5)
        for control in controls:
            panel = control['aria-controls']
            self.assertIn(panel, ids)
            self.assertIn(f"#{control['id']}:checked ~ #{panel} {{display:block}}", self.page)
        self.assertFalse(any(t in ('script', 'iframe') or 'src' in a for t, a in parser.tags))

    def test_every_marker_has_two_points_with_consistent_order(self):
        markers = [r["marker"] for r in self.groups["primary"]]
        for rows in self.groups.values():
            self.assertEqual([r["marker"] for r in rows], markers)
            svg = ElementTree.fromstring(draw(rows, self.qc))
            self.assertEqual(len(svg.findall(".//{*}circle")), 2*len(markers)+2)
            self.assertIn(f'{int(rows[0]["n"]):,} CELLS', "".join(svg.itertext()))

    def test_large_group_is_not_exactly_one_fifth(self):
        row = next(r for r in self.groups["larger"] if r["marker"] == "CD19")
        self.assertEqual((row["zero"], row["high"], row["extra_ties"]), ("1554", "1866", "293"))
        self.assertIn("1,554 / 1,866</td><td>23.7%</td><td>293", self.page)

    def test_duplicate_comparison_fails(self):
        rows = [r for group in self.groups.values() for r in group]
        with TemporaryDirectory() as directory:
            out = Path(directory)
            write_table(out / "sensitivity.tsv", rows + [rows[0]])
            (out / "cohort.json").write_text(json.dumps(self.qc))
            with self.assertRaises(ValueError):
                read_results(out)

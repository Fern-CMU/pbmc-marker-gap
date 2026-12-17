"""Exercise schema and provenance checks with deliberately tiny inputs."""
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from marker_gap.inputs import TOTALS, read_cells, read_panel, settings, verify


class InputTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.file = self.root / "test.tsv"
        self.row = ["b", 20, 10, 1, 30, 4, 2, 20]

    def read(self, *rows):
        with self.file.open("w") as f:
            writer = csv.writer(f, delimiter="\t")
            writer.writerow(["barcode", *TOTALS, "rna_X", "adt_Y"])
            writer.writerows(rows)
        return read_cells(self.file, [("Y", "X")])

    def test_duplicate_barcodes(self):
        with self.assertRaisesRegex(ValueError, "repeated"):
            self.read(self.row, self.row)

    def test_invalid_counts_and_totals(self):
        for i, value in [(1, 0), (3, 21), (5, 11), (6, 21), (7, -1), (7, "0.5")]:
            row = self.row.copy()
            row[i] = value
            with self.subTest(row=row), self.assertRaises(ValueError):
                self.read(row)

    def test_zero_rna_is_a_valid_observation(self):
        self.row[-2] = 0
        self.assertEqual(self.read(self.row)[0]["rna_X"], 0)

    def test_panel_must_be_one_to_one(self):
        self.file.write_text("marker\tgene\tantibody_name\nA\tX\tab1\nB\tX\tab2\n")
        with self.assertRaisesRegex(ValueError, "gene"):
            read_panel(self.file)

    def test_missing_manifest_entries(self):
        (self.root / "data").mkdir()
        (self.root / "data/SHA256SUMS").write_text("")
        with self.assertRaisesRegex(ValueError, "Missing"):
            verify(self.root)

    def test_config_rejects_invalid_parameters(self):
        original = json.loads((Path(__file__).resolve().parents[1] / "config/analysis.json").read_text())
        for edit in [{"primary_fraction": 0}, {"primary_fraction": 0.05},
                     {"max_mito_fraction": 2}, {"min_detected_genes": True}, {"typo": 1}]:
            self.file.write_text(json.dumps({**original, **edit}))
            with self.subTest(edit=edit), self.assertRaises(ValueError):
                settings(self.file)

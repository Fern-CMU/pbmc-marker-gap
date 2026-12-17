"""Synthetic paired counts separate cutoff ties, library depth and RNA zeros."""
from pathlib import Path
import unittest

from marker_gap.analysis import cohorts, measure
from marker_gap.inputs import load


def cell(x, y, rna=100, adt=100):
    return dict(rna_X=x, adt_Y=y, rna_umi=rna, adt_umi=adt, igg_umi=0, genes=10, mt_umi=5)


class AnalysisTests(unittest.TestCase):
    def test_cutoff_tie_in_denominator(self):
        data = [cell(1, 9), cell(0, 5), cell(2, 5), cell(0, 1)]
        r = measure(data, "Y", "X", 0.50, "primary")
        self.assertEqual((r["high"], r["zero"], r["extra_ties"]), (3, 1, 1))
        self.assertAlmostEqual(r["zero_rate"], 1/3)
        self.assertEqual(r["zero_all_rate"], 0.5)
        self.assertEqual(measure(data[::-1], "Y", "X", .50, "primary"), r)

    def test_relative_tag_fractions_can_reorder_cells(self):
        data = [cell(0, 9), cell(1, 6, adt=8), cell(1, 1)]
        self.assertEqual(measure(data, "Y", "X", .3, "primary")["zero"], 1)
        self.assertEqual(measure(data, "Y", "X", .3, "relative")["zero"], 0)

    def test_normalized_rna_ties(self):
        data = [cell(1, 2, rna=50), cell(2, 10, rna=100)]
        result = measure(data, "Y", "X", .5, "primary")
        self.assertIsNone(result["rho"])
        self.assertEqual(result["auc"], .5)

    def test_background_only_and_qc_thresholds(self):
        data = [cell(1, 5), cell(2, 7), cell(3, 2, rna=25), cell(1, 0, adt=0)]
        paired, qc = cohorts(data, {"min_detected_genes": 10, "max_mito_fraction": .05})
        self.assertEqual((len(paired), len(qc)), (3, 2))

    def test_empty_tail_and_constant_tag_fail(self):
        for tags in [(0, 0), (4, 4)]:
            with self.assertRaisesRegex(ValueError, "upper tail"):
                measure([cell(0, tag) for tag in tags], "Y", "X", .1, "primary")

    def test_frozen_cohort_and_examples(self):
        pairs, cells, cfg = load(Path(__file__).resolve().parents[1])
        paired, qc = cohorts(cells, cfg)
        self.assertEqual((len(pairs), len(cells), len(paired), len(qc)), (9, 7865, 7864, 7411))
        for m, g, expected in [("CD14", "CD14", (15, 787)), ("CD19", "CD19", (477, 787)),
                               ("PD-1", "PDCD1", (741, 798))]:
            row = measure(paired, m, g, cfg["primary_fraction"], "primary")
            self.assertEqual((row["zero"], row["high"]), expected)

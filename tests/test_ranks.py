"""Small examples and direct pair-count checks for rank statistics."""

import itertools
import math
import unittest

from marker_gap.ranks import auc, high_mask, midranks, spearman


class RankTests(unittest.TestCase):
    def test_midranks_preserve_order_and_ties(self):
        self.assertEqual(midranks([9, 0, 0, 4, 9]), [4.5, 1.5, 1.5, 3.0, 4.5])
        self.assertEqual(midranks([8, 8, 8]), [2.0] * 3)
        self.assertEqual(midranks([]), [])
        self.assertEqual(midranks([2**53 + 1, 2**53]), [2.0, 1.0])

    def test_spearman_with_and_without_ties(self):
        self.assertAlmostEqual(spearman([0, 0, 2], [0, 1, 2]), math.sqrt(3) / 2)
        self.assertEqual(spearman([3, 4, 5], [5, 2, 0]), -1.0)
        self.assertEqual(spearman([0, 0, 3], [2, 2, 4]), 1.0)
        self.assertIsNone(spearman([1, 1], [1, 2]))
        self.assertIsNone(spearman([1, 2], [1, 1]))

    def test_invalid_pairs(self):
        for x, y in [([], []), ([1], [2]), ([1, 2], [3]), (None, [1, 2])]:
            with self.subTest(x=x, y=y), self.assertRaises(ValueError):
                spearman(x, y)

    def test_invalid_measurements(self):
        for v in (math.nan, math.inf, -math.inf, None, "1"):
            for fn, args in [(midranks, ([1, v],)), (spearman, ([1, 2], [v, 0])),
                             (high_mask, ([1, v], 0.5)), (auc, ([1, v], [0, 1]))]:
                with self.subTest(value=v, fn=fn.__name__), self.assertRaises(ValueError):
                    fn(*args)

    def test_high_mask_rounds_up_and_includes_ties(self):
        self.assertEqual(high_mask([3, 7, 4, 4, 0], 0.25),
                         ([False, True, True, True, False], 4))
        self.assertEqual(high_mask([0, 0, 0], 0.1), ([True] * 3, 0))
        self.assertEqual(high_mask([1, 9, 4, 0], 0.5), ([False, True, True, False], 4))

    def test_invalid_cutoffs(self):
        for fraction in (0, 1, -0.1, 1.1, math.nan, math.inf, None):
            with self.subTest(fraction=fraction), self.assertRaises(ValueError):
                high_mask([1, 2], fraction)
        with self.assertRaises(ValueError):
            high_mask([], 0.5)

    def test_auc_matches_direct_positive_negative_comparisons(self):
        labels = [False, True, True, False]
        for scores in itertools.product(range(3), repeat=4):
            credit = sum((scores[p] > scores[n]) + 0.5 * (scores[p] == scores[n])
                         for p in (1, 2) for n in (0, 3))
            self.assertEqual(auc(scores, labels), credit / 4)

    def test_auc_missing_class_and_invalid_labels(self):
        self.assertIsNone(auc([1, 2], [True, True]))
        self.assertIsNone(auc([1, 2], [False, False]))
        for labels in ([True], [0, 2], [0, None]):
            with self.subTest(labels=labels), self.assertRaises(ValueError):
                auc([1, 2], labels)


if __name__ == "__main__":
    unittest.main()

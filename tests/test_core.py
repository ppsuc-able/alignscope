"""Independent tiny-case oracle and behavior tests for the Python core."""

from functools import lru_cache
from itertools import product
import math
import unittest

from alignscope.core import ScoreConfig, align, scan, substitution


def brute_global(a: str, b: str, config: ScoreConfig) -> float:
    """Enumerate valid paths independently of the dynamic-programming matrix."""
    @lru_cache(None)
    def visit(i: int, j: int, state: int) -> float:
        if i == len(a) and j == len(b):
            return 0.0
        options: list[float] = []
        if i < len(a) and j < len(b):
            options.append(substitution(a[i], b[j], config) + visit(i + 1, j + 1, 0))
        if i < len(a) and state in (0, 1):
            penalty = config.gap_open if state == 0 else config.gap_extend
            options.append(penalty + visit(i + 1, j, 1))
        if j < len(b) and state in (0, 2):
            penalty = config.gap_open if state == 0 else config.gap_extend
            options.append(penalty + visit(i, j + 1, 2))
        return max(options, default=-math.inf)
    return visit(0, 0, 0)


class AlignmentTests(unittest.TestCase):
    def test_global_scores_against_enumerated_paths(self) -> None:
        for match, mismatch, opening, extension in ((2, -3, -5, -1), (1, -2, -1, 0)):
            config = ScoreConfig("global", match, mismatch, opening, extension)
            sequences = ["".join(chars) for length in (1, 2, 3)
                         for chars in product("AC", repeat=length)]
            for a, b in product(sequences, repeat=2):
                with self.subTest(a=a, b=b, config=config):
                    self.assertAlmostEqual(align(a, b, config).score, brute_global(a, b, config))

    def test_local_scores_against_all_substring_paths(self) -> None:
        config = ScoreConfig("local", 2, -3, -5, -1)
        sequences = ("A", "AC", "CA", "AAC", "CCA", "NN")
        for a, b in product(sequences, repeat=2):
            expected = max([0.0] + [brute_global(a[i:k], b[j:l], config)
                                    for i in range(len(a)) for k in range(i + 1, len(a) + 1)
                                    for j in range(len(b)) for l in range(j + 1, len(b) + 1)])
            with self.subTest(a=a, b=b):
                self.assertAlmostEqual(align(a, b, config).score, expected)

    def test_coordinates_and_gap_cost(self) -> None:
        result = align("ACGT", "AGT", ScoreConfig())
        self.assertEqual(result.score, 1.0)
        self.assertEqual(result.pairs, ((0, 0), (2, 1), (3, 2)))
        self.assertEqual((result.aligned_a, result.aligned_b), ("ACGT", "A-GT"))

    def test_empty_local_alignment(self) -> None:
        result = align("AAAA", "CCCC", ScoreConfig(mode="local"))
        self.assertEqual(result.score, 0)
        self.assertEqual(result.pairs, ())

    def test_iupac_and_invalid_input(self) -> None:
        self.assertAlmostEqual(substitution("N", "A", ScoreConfig()), -1.75)
        with self.assertRaisesRegex(ValueError, "position 2"):
            align("AU", "AT", ScoreConfig())
        with self.assertRaises(ValueError):
            ScoreConfig(match=math.nan)
        with self.assertRaisesRegex(ValueError, "finite numbers"):
            ScoreConfig(match=True)

    def test_scan_frequency_and_bounds(self) -> None:
        grid = {"mode": "global", "alphabet": "dna", "match": [2], "mismatch": [-2, -3],
                "gap_open": [-4, -5], "gap_extend": [-1], "max_combinations": 4}
        report = scan("ACGT", "AGT", ScoreConfig(), grid)
        self.assertEqual(report["combination_count"], 4)
        self.assertEqual(report["reference_stability"], 1.0)
        self.assertEqual(report["traceback_tie_count"],
                         sum(row["has_tie_on_traceback"] for row in report["per_config"]))
        self.assertTrue(all(0 <= row["frequency"] <= 1 for row in report["pair_frequency"]))
        with self.assertRaisesRegex(ValueError, "exceeds limit"):
            scan("A", "A", ScoreConfig(), {**grid, "max_combinations": 3})


if __name__ == "__main__":
    unittest.main()

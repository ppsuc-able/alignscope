"""Independent Biopython score comparison for comparable affine-gap settings."""

import importlib.util
import math
import random
import unittest

from alignscope.core import IUPAC, ScoreConfig, align, substitution

HAS_BIOPYTHON = importlib.util.find_spec("Bio") is not None


def rescore_trace(a: str, b: str, result: object, config: ScoreConfig) -> float:
    """Recalculate a chosen path from its columns and gap runs."""
    aligned_a = result.aligned_a
    aligned_b = result.aligned_b
    assert len(aligned_a) == len(aligned_b)
    assert aligned_a.replace("-", "") == a[result.start_a:result.end_a]
    assert aligned_b.replace("-", "") == b[result.start_b:result.end_b]
    score = 0.0
    last_gap = 0
    for base_a, base_b in zip(aligned_a, aligned_b):
        if base_a == "-":
            gap = 1
        elif base_b == "-":
            gap = 2
        else:
            gap = 0
        if gap:
            score += config.gap_extend if gap == last_gap else config.gap_open
        else:
            score += substitution(base_a, base_b, config)
        last_gap = gap
    return score


class TraceValidationTests(unittest.TestCase):
    def test_trace_rescores_and_coordinates(self) -> None:
        rng = random.Random(20261202)
        for mode in ("global", "local"):
            for _ in range(100):
                a = "".join(rng.choices("ACGTN", k=rng.randint(1, 16)))
                b = "".join(rng.choices("ACGTN", k=rng.randint(1, 16)))
                config = ScoreConfig(mode=mode, gap_open=rng.choice((-4.0, -5.0)),
                                     gap_extend=rng.choice((-1.0, -2.0)))
                result = align(a, b, config)
                with self.subTest(mode=mode, a=a, b=b):
                    self.assertTrue(math.isclose(result.score, rescore_trace(a, b, result, config), abs_tol=1e-8))
                    self.assertEqual(list(result.pairs), sorted(result.pairs))
                    self.assertEqual(len(result.pairs), len(set(result.pairs)))


@unittest.skipUnless(HAS_BIOPYTHON, "install requirements-validation.txt to run Biopython oracle")
class BiopythonScoreTests(unittest.TestCase):
    def test_score_matches_pairwise_aligner(self) -> None:
        from Bio import Align
        from Bio.Align.substitution_matrices import Array

        rng = random.Random(20261202)
        alphabet = "ACGTRYSWKMBDHVN"
        for mode in ("global", "local"):
            for _ in range(100):
                a = "".join(rng.choices(alphabet, k=rng.randint(1, 20)))
                b = "".join(rng.choices(alphabet, k=rng.randint(1, 20)))
                config = ScoreConfig(mode=mode, mismatch=rng.choice((-2.0, -3.0)),
                                     gap_open=rng.choice((-4.0, -5.0)),
                                     gap_extend=rng.choice((-1.0, -2.0)))
                matrix = Array(alphabet=alphabet, dims=2)
                for base_a in IUPAC:
                    for base_b in IUPAC:
                        matrix[base_a, base_b] = substitution(base_a, base_b, config)
                oracle = Align.PairwiseAligner()
                oracle.mode = mode
                oracle.substitution_matrix = matrix
                oracle.open_gap_score = config.gap_open
                oracle.extend_gap_score = config.gap_extend
                oracle.epsilon = 1e-9
                actual = align(a, b, config).score
                expected = oracle.score(a, b)
                with self.subTest(mode=mode, a=a, b=b, config=config):
                    self.assertTrue(math.isclose(actual, expected, abs_tol=1e-8),
                                    f"AlignScope={actual}; Biopython={expected}")

    def test_known_model_difference_for_opposite_adjacent_gaps(self) -> None:
        from Bio import Align

        config = ScoreConfig("global", 2, -3, -1, 0)
        oracle = Align.PairwiseAligner()
        oracle.mode = "global"
        oracle.match_score = config.match
        oracle.mismatch_score = config.mismatch
        oracle.open_gap_score = config.gap_open
        oracle.extend_gap_score = config.gap_extend
        self.assertEqual(align("A", "C", config).score, -3.0)
        self.assertEqual(oracle.score("A", "C"), -2.0)

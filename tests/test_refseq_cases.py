"""Cached real-sequence smoke test; no ground-truth biological accuracy claim."""

from pathlib import Path
import hashlib
import importlib.util
import json
import math
import unittest

from alignscope.core import ScoreConfig, align

HAS_BIOPYTHON = importlib.util.find_spec("Bio") is not None
ROOT = Path(__file__).resolve().parents[1]
LOCAL_CASES = ROOT / "local-data" / "refseq_cases.json"
LOCAL_SCORES = ROOT / "examples" / "refseq_scores.local.json"


@unittest.skipUnless(HAS_BIOPYTHON and LOCAL_CASES.exists() and LOCAL_SCORES.exists(),
                     "fetch RefSeq locally and install requirements-validation.txt")
class RefseqCaseTests(unittest.TestCase):
    def test_cached_cases_match_biopython_global_score(self) -> None:
        from Bio import Align

        library = json.loads(LOCAL_CASES.read_text(encoding="utf-8"))
        fixture = json.loads(LOCAL_SCORES.read_text(encoding="utf-8"))
        expected_scores = {item["case_id"]: item["score"] for item in fixture["scores"]}
        config = ScoreConfig()
        oracle = Align.PairwiseAligner()
        oracle.mode = "global"
        oracle.match_score = config.match
        oracle.mismatch_score = config.mismatch
        oracle.open_gap_score = config.gap_open
        oracle.extend_gap_score = config.gap_extend
        oracle.epsilon = 1e-9
        for case in library["cases"]:
            record_a = library["records"][case["a"]]
            record_b = library["records"][case["b"]]
            a, b = record_a["sequence"], record_b["sequence"]
            with self.subTest(case=case["id"]):
                self.assertEqual(hashlib.sha256(a.encode("ascii")).hexdigest(), record_a["sha256"])
                self.assertEqual(hashlib.sha256(b.encode("ascii")).hexdigest(), record_b["sha256"])
                self.assertTrue(math.isclose(align(a, b, config).score, oracle.score(a, b), abs_tol=1e-8))
                self.assertTrue(math.isclose(expected_scores[case["id"]], oracle.score(a, b), abs_tol=1e-8))

from pathlib import Path
import json
import unittest

from alignscope.core import ScoreConfig, align


class ParityFixtureTests(unittest.TestCase):
    def test_python_matches_shared_browser_fixtures(self) -> None:
        path = Path(__file__).resolve().parents[1] / "examples" / "parity_cases.json"
        cases = json.loads(path.read_text(encoding="utf-8"))
        for case in cases:
            with self.subTest(case=case):
                result = align(case["a"], case["b"], ScoreConfig(mode=case["mode"]))
                self.assertAlmostEqual(result.score, case["score"])
                self.assertEqual([list(pair) for pair in result.pairs], case["pairs"])

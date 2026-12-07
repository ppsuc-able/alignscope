from pathlib import Path
from tempfile import TemporaryDirectory
import json
import unittest

from alignscope.cli import main
from alignscope.data import read_fasta, simulate


class DataAndCliTests(unittest.TestCase):
    def test_simulation_reproducibility_and_mapping(self) -> None:
        first = simulate(80, 0.1, 0.05, 0.05, 42)
        self.assertEqual(first, simulate(80, 0.1, 0.05, 0.05, 42))
        self.assertNotEqual(first["reference"], first["query"])
        self.assertTrue(all(0 <= i < len(first["reference"]) and 0 <= j < len(first["query"])
                            for i, j in first["truth_pairs"]))
        self.assertEqual(first["kind"], "simulated")
        with self.assertRaisesRegex(ValueError, "longer than 1000"):
            simulate(1000, 0.0, 1.0, 0.0, 42)

    def test_fasta_rejects_multiple_records(self) -> None:
        with TemporaryDirectory() as directory:
            path = Path(directory) / "bad.fa"
            path.write_text(">one\nAC\n>two\nGT\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "exactly one"):
                read_fasta(path)

    def test_cli_end_to_end(self) -> None:
        with TemporaryDirectory() as directory:
            root = Path(directory)
            simulated = root / "simulated"
            self.assertEqual(main(["simulate", "--length", "30", "--seed", "17", "--out", str(simulated)]), 0)
            self.assertTrue((simulated / "events.json").exists())
            alignment = root / "alignment"
            self.assertEqual(main(["align", "--seq-a", str(simulated / "reference.fa"),
                                   "--seq-b", str(simulated / "query.fa"), "--out", str(alignment)]), 0)
            self.assertIn("alignment", json.loads((alignment / "alignment.json").read_text(encoding="utf-8")))
            grid = root / "grid.json"
            grid.write_text(json.dumps({"mode": "global", "alphabet": "dna", "match": [2],
                                        "mismatch": [-2, -3], "gap_open": [-4, -5],
                                        "gap_extend": [-1], "max_combinations": 8}), encoding="utf-8")
            scan_dir = root / "scan"
            self.assertEqual(main(["scan", "--seq-a", str(simulated / "reference.fa"),
                                   "--seq-b", str(simulated / "query.fa"), "--grid", str(grid),
                                   "--out", str(scan_dir)]), 0)
            self.assertTrue((scan_dir / "pair_frequency.csv").exists())
            benchmark = root / "benchmark"
            self.assertEqual(main(["benchmark", "--length", "30", "--seed", "17",
                                   "--repeats", "2", "--grid", str(grid), "--out", str(benchmark)]), 0)
            report = json.loads((benchmark / "summary.json").read_text(encoding="utf-8"))
            self.assertEqual(report["repeats"], 2)
            self.assertEqual(len(report["runs"]), 2)
            self.assertTrue(all(row["stable_predicted_pairs"] <= row["baseline_predicted_pairs"]
                                for row in report["runs"]))
            self.assertTrue(all(row["retained_fraction"] is None or 0 <= row["retained_fraction"] <= 1
                                for row in report["runs"]))


if __name__ == "__main__":
    unittest.main()

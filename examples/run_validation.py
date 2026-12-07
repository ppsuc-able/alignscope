"""Rebuild two exploratory synthetic scenarios and preserve their raw outputs.

These conditions were chosen after an initial low-edit smoke test. They are
exploratory examples, not a preregistered confirmatory biological experiment.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.metadata
import json
from pathlib import Path
import platform
import statistics
import sys
from typing import Any

from alignscope import __version__
from alignscope.cli import main

GRID = Path(__file__).with_name("scan_grid.json")
SCENARIOS = (
    {"name": "low_edit", "length": 120, "sub": 0.04, "ins": 0.01, "del": 0.01,
     "seed": 20261127, "repeats": 20},
    {"name": "high_edit", "length": 80, "sub": 0.12, "ins": 0.08, "del": 0.08,
     "seed": 20261202, "repeats": 20},
)
METRICS = ("reference_stability", "baseline_precision", "baseline_recall",
           "stable_precision", "stable_recall", "retained_fraction")


def installed_version(package: str) -> str | None:
    try:
        return importlib.metadata.version(package)
    except importlib.metadata.PackageNotFoundError:
        return None


def summarize(rows: list[dict[str, Any]]) -> dict[str, Any]:
    report: dict[str, Any] = {"case_count": len(rows),
                              "traceback_tie_cases": sum(bool(row["reference_has_tie_on_traceback"])
                                                          for row in rows)}
    for metric in METRICS:
        defined = [row[metric] for row in rows if row[metric] is not None]
        report[f"mean_{metric}"] = statistics.fmean(defined) if defined else None
        report[f"defined_{metric}"] = len(defined)
    return report


def main_script(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Reproduce exploratory simulated validation outputs")
    parser.add_argument("--out", type=Path, default=Path("examples/validation_20261202"))
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    summaries: list[dict[str, Any]] = []
    for scenario in SCENARIOS:
        destination = args.out / scenario["name"]
        exit_code = main(["benchmark", "--length", str(scenario["length"]),
                          "--sub-rate", str(scenario["sub"]), "--ins-rate", str(scenario["ins"]),
                          "--del-rate", str(scenario["del"]), "--seed", str(scenario["seed"]),
                          "--repeats", str(scenario["repeats"]), "--grid", str(GRID),
                          "--out", str(destination)])
        if exit_code:
            return exit_code
        output = json.loads((destination / "summary.json").read_text(encoding="utf-8"))
        summaries.append({"scenario": scenario["name"], **summarize(output["runs"])})

    manifest = {"kind": "exploratory synthetic validation; no biological ground truth",
                "python": platform.python_version(), "platform": platform.platform(),
                "alignscope": __version__, "biopython": installed_version("biopython"),
                "numpy": installed_version("numpy"),
                "grid_sha256": hashlib.sha256(GRID.read_bytes()).hexdigest(),
                "scenarios": SCENARIOS, "summary": summaries,
                "metric_note": "stable pairs are a frequency-filtered subset of the reference path; means exclude undefined values; tie flag is traceback-local"}
    (args.out / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    with (args.out / "overview.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=summaries[0].keys())
        writer.writeheader()
        writer.writerows(summaries)
    print(args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main_script())

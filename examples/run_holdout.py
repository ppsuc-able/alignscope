"""Run the fixed, synthetic held-out seed matrix in docs/holdout_protocol.md."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import platform
import statistics
import sys
from typing import Any

from alignscope import __version__
from alignscope.cli import main as cli_main

ROOT = Path(__file__).resolve().parents[1]
GRID = ROOT / "examples" / "scan_grid.json"
SCENARIOS = (
    ("short_low", 80, 0.04, 0.01, 0.01, 20270001),
    ("short_high", 80, 0.12, 0.08, 0.08, 20270101),
    ("long_low", 160, 0.04, 0.01, 0.01, 20270201),
    ("long_high", 160, 0.12, 0.08, 0.08, 20270301),
)
REPEATS = 20
THRESHOLD = 0.8
METRICS = ("reference_stability", "baseline_precision", "baseline_recall",
           "stable_precision", "stable_recall", "retained_fraction")


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def summarize(rows: list[dict[str, Any]]) -> dict[str, Any]:
    summary: dict[str, Any] = {
        "count": len(rows),
        "traceback_tie_cases": sum(bool(row["reference_has_tie_on_traceback"]) for row in rows),
    }
    for metric in METRICS:
        values = [row[metric] for row in rows if row[metric] is not None]
        summary[f"mean_{metric}"] = statistics.fmean(values) if values else None
        summary[f"defined_{metric}"] = len(values)
    return summary


def run(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Reproduce the fixed synthetic held-out seed matrix")
    parser.add_argument("--out", type=Path, default=ROOT / "examples" / "holdout_20261205")
    args = parser.parse_args(argv)
    if args.out.exists() and any(args.out.iterdir()):
        parser.error(f"output directory is not empty: {args.out}; choose a new --out to preserve raw results")
    args.out.mkdir(parents=True, exist_ok=True)
    summaries = []
    hashes = {}
    for name, length, sub, ins, delete, seed in SCENARIOS:
        destination = args.out / name
        exit_code = cli_main([
            "benchmark", "--length", str(length), "--sub-rate", str(sub),
            "--ins-rate", str(ins), "--del-rate", str(delete), "--seed", str(seed),
            "--repeats", str(REPEATS), "--threshold", str(THRESHOLD),
            "--grid", str(GRID), "--out", str(destination),
        ])
        if exit_code:
            return exit_code
        report_path = destination / "summary.json"
        report = json.loads(report_path.read_text(encoding="utf-8"))
        summaries.append({"scenario": name, **summarize(report["runs"])})
        hashes[name] = {"runs.csv": sha256(destination / "runs.csv"),
                        "summary.json": sha256(report_path)}
    manifest = {
        "kind": "fixed held-out-seed synthetic validation; not biological samples or external preregistration",
        "protocol": "docs/holdout_protocol.md", "python": platform.python_version(),
        "platform": platform.platform(), "alignscope": __version__,
        "grid_sha256": sha256(GRID), "threshold": THRESHOLD, "repeats": REPEATS,
        "scenarios": [dict(name=n, length=l, sub=s, ins=i, deletion=d, first_seed=seed)
                      for n, l, s, i, d, seed in SCENARIOS],
        "summary": summaries, "output_sha256": hashes,
        "metric_note": "Means exclude undefined values; stable pairs are a filtered subset of the reference path; tie flag is traceback-local",
    }
    (args.out / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    with (args.out / "overview.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=summaries[0].keys())
        writer.writeheader()
        writer.writerows(summaries)
    print(args.out)
    return 0


if __name__ == "__main__":
    sys.exit(run())

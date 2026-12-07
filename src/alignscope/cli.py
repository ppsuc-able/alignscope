"""Offline command-line interface. Reports contain raw inputs' hashes, not paths alone."""

from __future__ import annotations

import argparse
import csv
from dataclasses import asdict
import json
import logging
from pathlib import Path
import sys
from typing import Any

from . import __version__
from .core import ScoreConfig, align, scan
from .data import read_fasta, sequence_sha256, simulate, write_fasta

LOG = logging.getLogger("alignscope")


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def _output_dir(path: str) -> Path:
    output = Path(path)
    output.mkdir(parents=True, exist_ok=True)
    return output


def _config(args: argparse.Namespace) -> ScoreConfig:
    return ScoreConfig(args.mode, args.match, args.mismatch, args.gap_open, args.gap_extend)


def _sequences(args: argparse.Namespace) -> tuple[str, str]:
    _, sequence_a = read_fasta(Path(args.seq_a))
    _, sequence_b = read_fasta(Path(args.seq_b))
    return sequence_a, sequence_b


def _metadata(a: str, b: str) -> dict[str, Any]:
    return {"program_version": __version__, "sha256_sequence_a": sequence_sha256(a),
            "sha256_sequence_b": sequence_sha256(b), "length_a": len(a), "length_b": len(b)}


def _grid(path: str) -> dict[str, Any]:
    try:
        value = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        raise ValueError(f"cannot read grid {path}: {error}") from error
    if not isinstance(value, dict):
        raise ValueError("grid JSON must be an object")
    return value


def _metrics(pairs: set[tuple[int, int]], truth: set[tuple[int, int]]) -> dict[str, float | None]:
    correct = len(pairs & truth)
    return {"precision": correct / len(pairs) if pairs else None,
            "recall": correct / len(truth) if truth else None,
            "predicted_pairs": len(pairs), "truth_pairs": len(truth)}


def _add_scores(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--mode", choices=("global", "local"), default="global")
    parser.add_argument("--match", type=float, default=2.0)
    parser.add_argument("--mismatch", type=float, default=-3.0)
    parser.add_argument("--gap-open", type=float, default=-5.0)
    parser.add_argument("--gap-extend", type=float, default=-1.0)


def _add_simulation(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--length", type=int, default=120)
    parser.add_argument("--sub-rate", type=float, default=0.04)
    parser.add_argument("--ins-rate", type=float, default=0.01)
    parser.add_argument("--del-rate", type=float, default=0.01)
    parser.add_argument("--seed", type=int, default=20261127)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="alignscope", description="DNA alignment parameter stability")
    parser.add_argument("--verbose", action="store_true")
    commands = parser.add_subparsers(dest="command", required=True)
    simulation = commands.add_parser("simulate", help="generate an explicitly simulated FASTA pair")
    _add_simulation(simulation)
    simulation.add_argument("--out", required=True)
    for name in ("align", "scan"):
        command = commands.add_parser(name, help=f"run {name} on two single-record FASTA files")
        command.add_argument("--seq-a", required=True)
        command.add_argument("--seq-b", required=True)
        _add_scores(command)
        if name == "scan":
            command.add_argument("--grid", required=True)
        command.add_argument("--out", required=True)
    benchmark = commands.add_parser("benchmark", help="evaluate baseline and stable pairs on simulated truth")
    _add_simulation(benchmark)
    _add_scores(benchmark)
    benchmark.add_argument("--grid", required=True)
    benchmark.add_argument("--repeats", type=int, default=20)
    benchmark.add_argument("--threshold", type=float, default=0.8)
    benchmark.add_argument("--out", required=True)
    return parser


def run(args: argparse.Namespace) -> Path:
    if args.command == "simulate":
        case = simulate(args.length, args.sub_rate, args.ins_rate, args.del_rate, args.seed)
        output = _output_dir(args.out)
        write_fasta(output / "reference.fa", "simulated_reference", case["reference"])
        write_fasta(output / "query.fa", "simulated_query", case["query"])
        _write_json(output / "events.json", case)
        return output
    if args.command == "align":
        a, b = _sequences(args)
        config = _config(args)
        result = align(a, b, config)
        output = _output_dir(args.out)
        _write_json(output / "alignment.json", {"metadata": _metadata(a, b),
                    "config": asdict(config), "alignment": result.to_dict()})
        (output / "alignment.txt").write_text(f"score: {result.score}\n{result.aligned_a}\n{result.aligned_b}\n", encoding="utf-8")
        return output
    if args.command == "scan":
        a, b = _sequences(args)
        result = scan(a, b, _config(args), _grid(args.grid))
        output = _output_dir(args.out)
        _write_json(output / "summary.json", {"metadata": _metadata(a, b), **result})
        with (output / "pair_frequency.csv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=("index_a", "index_b", "count", "frequency"))
            writer.writeheader()
            writer.writerows(result["pair_frequency"])
        return output
    if args.command == "benchmark":
        if not 1 <= args.repeats <= 100:
            raise ValueError("repeats must be from 1 to 100")
        if not 0 <= args.threshold <= 1:
            raise ValueError("threshold must be between 0 and 1")
        config, grid = _config(args), _grid(args.grid)
        rows: list[dict[str, Any]] = []
        for offset in range(args.repeats):
            seed = args.seed + offset
            case = simulate(args.length, args.sub_rate, args.ins_rate, args.del_rate, seed)
            result = scan(case["reference"], case["query"], config, grid)
            truth = {tuple(pair) for pair in case["truth_pairs"]}
            baseline = set(map(tuple, result["reference"]["pairs"]))
            # A filtered reference remains a compatible partial alignment.
            # Pooling high-frequency pairs from different paths may produce
            # crossing or one-to-many pairs, so it is not a valid baseline.
            stable = baseline & {(entry["index_a"], entry["index_b"])
                                 for entry in result["pair_frequency"]
                                 if entry["frequency"] >= args.threshold}
            rows.append({"seed": seed, "sha256_reference": case["sha256_reference"],
                         "sha256_query": case["sha256_query"],
                         **{f"baseline_{key}": value for key, value in _metrics(baseline, truth).items()},
                         **{f"stable_{key}": value for key, value in _metrics(stable, truth).items()},
                         "retained_fraction": len(stable) / len(baseline) if baseline else None,
                         "reference_has_tie_on_traceback": result["reference"]["has_tie_on_traceback"],
                         "traceback_tie_count": result["traceback_tie_count"],
                         "reference_stability": result["reference_stability"]})
        output = _output_dir(args.out)
        with (output / "runs.csv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)
        _write_json(output / "summary.json", {"kind": "simulated benchmark", "program_version": __version__,
                    "config": asdict(config), "grid": grid, "repeats": args.repeats,
                    "first_seed": args.seed, "threshold": args.threshold,
                    "rates": {"substitution": args.sub_rate, "insertion": args.ins_rate,
                              "deletion": args.del_rate}, "length": args.length,
                    "interpretation": "Mapping truth is generated by the simulator; stable pairs are a frequency-filtered subset of the reference alignment. Empty prediction has undefined precision. Tie flag covers only the chosen traceback.",
                    "runs": rows})
        return output
    raise ValueError(f"unknown command {args.command}")


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.DEBUG if args.verbose else logging.INFO, format="%(levelname)s %(message)s")
    try:
        output = run(args)
    except (ValueError, OSError) as error:
        LOG.error("%s", error)
        return 2
    print(output)
    return 0


if __name__ == "__main__":
    sys.exit(main())

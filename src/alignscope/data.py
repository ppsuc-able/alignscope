"""Strict single-record FASTA parsing and reproducible simulated edit cases."""

from __future__ import annotations

import hashlib
from pathlib import Path
import random
from typing import Any

from .core import MAX_LENGTH, validate_sequence


def read_fasta(path: Path) -> tuple[str, str]:
    """Return (record ID, DNA sequence); refuse silently concatenating records."""
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except OSError as error:
        raise ValueError(f"cannot read {path}: {error}") from error
    headers = [index for index, line in enumerate(lines) if line.startswith(">")]
    if len(headers) != 1 or headers[0] != 0:
        raise ValueError(f"{path} must contain exactly one FASTA record")
    identifier = lines[0][1:].strip().split(maxsplit=1)
    if not identifier:
        raise ValueError(f"{path} has an empty FASTA identifier")
    sequence = "".join(line.strip() for line in lines[1:] if line.strip())
    if any(char.isspace() for char in sequence):
        raise ValueError(f"{path} contains whitespace inside a sequence line")
    return identifier[0], validate_sequence(sequence, str(path))


def write_fasta(path: Path, identifier: str, sequence: str) -> None:
    path.write_text(f">{identifier}\n" + "\n".join(sequence[i:i + 70] for i in range(0, len(sequence), 70)) + "\n",
                    encoding="utf-8")


def sequence_sha256(sequence: str) -> str:
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


def simulate(length: int, sub_rate: float, ins_rate: float, del_rate: float,
             seed: int) -> dict[str, Any]:
    """Generate an explicitly simulated case and a source-to-query index map.

    Each source base gets at most one substitution/deletion; an insertion may
    follow it. The mapping is by construction, not an inferred alignment.
    Time and memory are O(length).
    """
    if not 2 <= length <= MAX_LENGTH:
        raise ValueError(f"length must be from 2 to {MAX_LENGTH}")
    for name, rate in (("sub_rate", sub_rate), ("ins_rate", ins_rate), ("del_rate", del_rate)):
        if not 0 <= rate <= 1:
            raise ValueError(f"{name} must be between 0 and 1")
    if sub_rate + del_rate > 1:
        raise ValueError("sub_rate + del_rate must not exceed 1")
    if not 0 <= seed <= 2**32 - 1:
        raise ValueError("seed must be an unsigned 32-bit integer")
    rng = random.Random(seed)
    bases = "ACGT"
    reference = "".join(rng.choice(bases) for _ in range(length))
    query: list[str] = []
    truth: list[tuple[int, int]] = []
    events: list[dict[str, Any]] = []
    for index, base in enumerate(reference):
        draw = rng.random()
        if draw < del_rate:
            events.append({"type": "deletion", "source_index": index, "base": base})
        else:
            new_base = base
            if draw < del_rate + sub_rate:
                new_base = rng.choice([candidate for candidate in bases if candidate != base])
                events.append({"type": "substitution", "source_index": index,
                               "from": base, "to": new_base})
            truth.append((index, len(query)))
            query.append(new_base)
        if rng.random() < ins_rate:
            inserted = rng.choice(bases)
            events.append({"type": "insertion_after", "source_index": index,
                           "query_index": len(query), "base": inserted})
            query.append(inserted)
    if not query:
        raise ValueError("simulation generated an empty query; change seed or rates")
    if len(query) > MAX_LENGTH:
        raise ValueError(f"simulation generated a query longer than {MAX_LENGTH} nt; reduce length or ins_rate")
    return {"kind": "simulated", "seed": seed, "length": length,
            "rates": {"substitution": sub_rate, "insertion": ins_rate, "deletion": del_rate},
            "reference": reference, "query": "".join(query),
            "truth_pairs": truth, "events": events,
            "sha256_reference": sequence_sha256(reference),
            "sha256_query": sequence_sha256("".join(query))}

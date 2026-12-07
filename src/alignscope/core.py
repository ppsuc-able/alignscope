"""Three-state affine-gap alignment and finite parameter-grid stability.

One alignment takes O(mn) time and memory. A K-setting scan takes O(Kmn)
time and O(mn + K*min(m,n)) memory for the current matrix and pair counts.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from itertools import product
import math
from typing import Any, Literal

Mode = Literal["global", "local"]
Pair = tuple[int, int]
EPS = 1e-9
MAX_LENGTH = 1000

IUPAC: dict[str, frozenset[str]] = {
    "A": frozenset("A"), "C": frozenset("C"),
    "G": frozenset("G"), "T": frozenset("T"),
    "R": frozenset("AG"), "Y": frozenset("CT"),
    "S": frozenset("GC"), "W": frozenset("AT"),
    "K": frozenset("GT"), "M": frozenset("AC"),
    "B": frozenset("CGT"), "D": frozenset("AGT"),
    "H": frozenset("ACT"), "V": frozenset("ACG"),
    "N": frozenset("ACGT"),
}


def validate_sequence(sequence: str, name: str) -> str:
    clean = sequence.upper()
    if not clean:
        raise ValueError(f"{name} is empty")
    if len(clean) > MAX_LENGTH:
        raise ValueError(f"{name} exceeds {MAX_LENGTH} nt")
    for index, base in enumerate(clean, 1):
        if base not in IUPAC:
            raise ValueError(f"{name} has unsupported DNA symbol {base!r} at position {index}")
    return clean


@dataclass(frozen=True)
class ScoreConfig:
    mode: Mode = "global"
    match: float = 2.0
    mismatch: float = -3.0
    gap_open: float = -5.0
    gap_extend: float = -1.0

    def __post_init__(self) -> None:
        if self.mode not in ("global", "local"):
            raise ValueError("mode must be global or local")
        values = (self.match, self.mismatch, self.gap_open, self.gap_extend)
        if any(isinstance(value, bool) or not isinstance(value, (int, float))
               or not math.isfinite(value) for value in values):
            raise ValueError("all scores must be finite numbers")
        if self.match < 0 or self.mismatch > 0 or self.gap_open > 0 or self.gap_extend > 0:
            raise ValueError("match must be nonnegative; mismatch and gap scores nonpositive")


@dataclass(frozen=True)
class Alignment:
    score: float
    aligned_a: str
    aligned_b: str
    pairs: tuple[Pair, ...]
    start_a: int
    end_a: int
    start_b: int
    end_b: int
    has_tie_on_traceback: bool

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def substitution(a: str, b: str, config: ScoreConfig) -> float:
    """Expected score under uniform bases within each IUPAC symbol."""
    bases_a, bases_b = IUPAC[a], IUPAC[b]
    same = len(bases_a & bases_b) / (len(bases_a) * len(bases_b))
    return same * config.match + (1.0 - same) * config.mismatch


def align(sequence_a: str, sequence_b: str, config: ScoreConfig) -> Alignment:
    """Choose one deterministic optimum; tie flag only covers its traceback."""
    a = validate_sequence(sequence_a, "sequence_a")
    b = validate_sequence(sequence_b, "sequence_b")
    m, n = len(a), len(b)
    width, size = n + 1, (m + 1) * (n + 1)
    local = config.mode == "local"
    initial = 0.0 if local else -math.inf
    scores = [[initial] * size for _ in range(3)]
    parents = [[-1] * size for _ in range(3)]
    scores[0][0] = 0.0
    best_score, best_pos, best_state = 0.0, 0, 0

    for i in range(m + 1):
        for j in range(n + 1):
            if i == 0 and j == 0:
                continue
            pos = i * width + j
            if not local and i == 0:
                previous = pos - 1
                parent = 0 if j == 1 else 2
                penalty = config.gap_open if j == 1 else config.gap_extend
                scores[2][pos] = scores[parent][previous] + penalty
                parents[2][pos] = parent
                continue
            if not local and j == 0:
                previous = pos - width
                parent = 0 if i == 1 else 1
                penalty = config.gap_open if i == 1 else config.gap_extend
                scores[1][pos] = scores[parent][previous] + penalty
                parents[1][pos] = parent
                continue
            if i == 0 or j == 0:
                continue

            diagonal, up, left = pos - width - 1, pos - width, pos - 1
            prior = [scores[state][diagonal] for state in range(3)]
            parent = max(range(3), key=lambda state: prior[state])
            paired = prior[parent] + substitution(a[i - 1], b[j - 1], config)
            if not local or paired > EPS:
                scores[0][pos], parents[0][pos] = paired, parent
            else:
                scores[0][pos] = 0.0

            opened = scores[0][up] + config.gap_open
            extended = scores[1][up] + config.gap_extend
            gap_a = max(opened, extended)
            if not local or gap_a > EPS:
                scores[1][pos] = gap_a
                parents[1][pos] = 0 if opened >= extended - EPS else 1
            else:
                scores[1][pos] = 0.0

            opened = scores[0][left] + config.gap_open
            extended = scores[2][left] + config.gap_extend
            gap_b = max(opened, extended)
            if not local or gap_b > EPS:
                scores[2][pos] = gap_b
                parents[2][pos] = 0 if opened >= extended - EPS else 2
            else:
                scores[2][pos] = 0.0

            if local:
                for state in range(3):
                    value = scores[state][pos]
                    if value > best_score + EPS:
                        best_score, best_pos, best_state = value, pos, state

    if not local:
        best_pos = m * width + n
        best_state = max(range(3), key=lambda state: scores[state][best_pos])
        best_score = scores[best_state][best_pos]
    if local and best_score <= EPS:
        return Alignment(0.0, "", "", (), 0, 0, 0, 0, False)

    i, j, state = best_pos // width, best_pos % width, best_state
    end_a, end_b = i, j
    columns_a: list[str] = []
    columns_b: list[str] = []
    pairs: list[Pair] = []
    has_tie = sum(abs(scores[k][best_pos] - best_score) <= EPS for k in range(3)) > 1

    while (scores[state][i * width + j] > EPS if local else i > 0 or j > 0):
        pos = i * width + j
        parent = parents[state][pos]
        if parent < 0:
            break
        if state == 0:
            diagonal = pos - width - 1
            chosen = scores[parent][diagonal]
            if sum(math.isfinite(scores[k][diagonal]) and abs(scores[k][diagonal] - chosen) <= EPS for k in range(3)) > 1:
                has_tie = True
            columns_a.append(a[i - 1])
            columns_b.append(b[j - 1])
            pairs.append((i - 1, j - 1))
            i -= 1
            j -= 1
        elif state == 1:
            up = pos - width
            opened = scores[0][up] + config.gap_open
            extended = scores[1][up] + config.gap_extend
            if math.isfinite(opened) and abs(opened - extended) <= EPS:
                has_tie = True
            columns_a.append(a[i - 1])
            columns_b.append("-")
            i -= 1
        else:
            left = pos - 1
            opened = scores[0][left] + config.gap_open
            extended = scores[2][left] + config.gap_extend
            if math.isfinite(opened) and abs(opened - extended) <= EPS:
                has_tie = True
            columns_a.append("-")
            columns_b.append(b[j - 1])
            j -= 1
        state = parent

    return Alignment(best_score, "".join(reversed(columns_a)), "".join(reversed(columns_b)),
                     tuple(reversed(pairs)), i, end_a, j, end_b, has_tie)


def scan(sequence_a: str, sequence_b: str, reference_config: ScoreConfig,
         grid: dict[str, Any]) -> dict[str, Any]:
    """Enumerate a finite explicit grid and count aligned original-index pairs."""
    if not isinstance(grid, dict):
        raise ValueError("grid must be a JSON object")
    if grid.get("alphabet", "dna") != "dna":
        raise ValueError("only DNA/IUPAC is implemented in the Python core")
    if grid.get("mode", reference_config.mode) != reference_config.mode:
        raise ValueError("grid mode differs from reference mode")
    names = ("match", "mismatch", "gap_open", "gap_extend")
    values: list[list[float]] = []
    for name in names:
        item = grid.get(name)
        if not isinstance(item, list) or not item or any(isinstance(v, bool) or not isinstance(v, (int, float)) for v in item):
            raise ValueError(f"grid {name} must be a nonempty numeric array")
        if len(item) != len(set(item)):
            raise ValueError(f"grid {name} contains duplicates")
        values.append([float(v) for v in item])
    limit = grid.get("max_combinations", 64)
    if isinstance(limit, bool) or not isinstance(limit, int) or not 1 <= limit <= 64:
        raise ValueError("max_combinations must be an integer from 1 to 64")
    combinations = math.prod(len(group) for group in values)
    if combinations > limit:
        raise ValueError(f"grid has {combinations} combinations, exceeds limit {limit}")

    reference = align(sequence_a, sequence_b, reference_config)
    reference_pairs = set(reference.pairs)
    counts: dict[Pair, int] = {}
    rows: list[dict[str, Any]] = []
    for match, mismatch, gap_open, gap_extend in product(*values):
        config = ScoreConfig(reference_config.mode, match, mismatch, gap_open, gap_extend)
        result = align(sequence_a, sequence_b, config)
        current = set(result.pairs)
        for pair in current:
            counts[pair] = counts.get(pair, 0) + 1
        union = reference_pairs | current
        rows.append({"config": asdict(config), "score": result.score, "pair_count": len(current),
                     "jaccard_to_reference": len(reference_pairs & current) / len(union) if union else None,
                     "has_tie_on_traceback": result.has_tie_on_traceback})

    frequencies = [{"index_a": i, "index_b": j, "count": count,
                    "frequency": count / combinations}
                   for (i, j), count in sorted(counts.items())]
    stability = (sum(counts.get(pair, 0) / combinations for pair in reference.pairs) / len(reference.pairs)
                 if reference.pairs else None)
    return {"reference": reference.to_dict(), "reference_config": asdict(reference_config),
            "grid": grid, "combination_count": combinations, "per_config": rows,
            "pair_frequency": frequencies, "reference_stability": stability,
            "coverage_a": len(reference.pairs) / len(sequence_a),
            "coverage_b": len(reference.pairs) / len(sequence_b),
            "traceback_tie_count": sum(row["has_tie_on_traceback"] for row in rows),
            "frequency_definition": "Fraction of selected grid settings containing the pair; not a confidence probability.",
            "tie_note": "One deterministic optimum per setting; tie flag is limited to the chosen traceback. Adjacent opposite gap runs are disallowed, which may differ from other aligners."}

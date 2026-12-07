"""Build score fixtures from cached versioned cases; scores are not biological truth."""

from pathlib import Path
import json

from alignscope.core import ScoreConfig, align

ROOT = Path(__file__).resolve().parents[1]
library = json.loads((ROOT / "local-data/refseq_cases.json").read_text(encoding="utf-8"))
config = ScoreConfig()
scores = []
for case in library["cases"]:
    a = library["records"][case["a"]]
    b = library["records"][case["b"]]
    scores.append({"case_id": case["id"], "accession_a": a["accession"],
                   "accession_b": b["accession"], "sha256_a": a["sha256"],
                   "sha256_b": b["sha256"], "score": align(a["sequence"], b["sequence"], config).score})
output = {"note": "Cached-case score parity fixture; not an alignment ground truth.",
          "config": {"mode": config.mode, "match": config.match, "mismatch": config.mismatch,
                     "gap_open": config.gap_open, "gap_extend": config.gap_extend},
          "scores": scores}
(ROOT / "examples/refseq_scores.local.json").write_text(json.dumps(output, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

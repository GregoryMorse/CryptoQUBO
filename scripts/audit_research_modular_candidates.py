#!/usr/bin/env python3
"""List nonempty standalone modular-QUBO research candidates recursively."""

from __future__ import annotations

import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import load_modular_cache


def main() -> None:
  results = ROOT / "research_results" / "fixed_modular_qubo"
  catalog = load_modular_cache()
  records = []
  for path in results.rglob("*.json"):
    try:
      payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
      continue
    if not isinstance(payload, dict):
      continue
    coefficients = payload.get("coefficients")
    if not isinstance(coefficients, list) or not coefficients:
      continue
    if not isinstance(payload.get("modulus"), int):
      continue
    modulus = int(payload["modulus"])
    square = payload.get("relation") == "square"
    target = -1 if square else int(payload.get("target", 0)) % modulus
    key = (modulus, target, square)
    records.append({
      "path": path.relative_to(ROOT).as_posix(),
      "status": payload.get("status"),
      "modulus": modulus,
      "target": target,
      "square": square,
      "original_bits": payload.get("original_bits"),
      "auxiliary_bits": payload.get("auxiliary_bits"),
      "coefficient_count": len(coefficients),
      "cataloged": key in catalog,
    })
  print(json.dumps({
    "count": len(records),
    "uncataloged_count": sum(
      not record["cataloged"] for record in records
    ),
    "records": sorted(
      records,
      key=lambda record: (
        record["cataloged"],
        record["modulus"],
        record["target"],
        record["path"],
      ),
    ),
  }, indent=2))


if __name__ == "__main__":
  main()

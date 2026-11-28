#!/usr/bin/env python3
"""Select the lexicographically best verified-looking SAT record from JSONL."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def quality(record: dict) -> tuple[int, int, int]:
  coefficients = tuple(map(int, record["coefficients"]))
  return (
    int(record.get("max_abs_coefficient", max(map(abs, coefficients)))),
    int(record.get("nonzero_coefficients", sum(value != 0 for value in coefficients))),
    int(record.get("coefficient_l1", sum(map(abs, coefficients)))),
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("inputs", type=Path, nargs="+")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  records = []
  for path in args.inputs:
    records.extend(
      json.loads(line)
      for line in path.read_text(encoding="utf-8").splitlines()
      if line.strip()
    )
  sat = [
    record for record in records
    if record.get("status") == "sat" and record.get("coefficients")
  ]
  if not sat:
    raise SystemExit("no SAT certificates found")
  best = min(sat, key=lambda record: (
    len(record.get("left_basis", record.get("input_basis", ())))
    + len(record.get("right_basis", record.get("output_basis", ())))
    + int(record.get("auxiliary_bits", 0)),
    int(record.get("auxiliary_bits", 0)),
    *quality(record),
  ))
  best.setdefault("auxiliary_bits", 0)
  best["selected_from"] = [str(path) for path in args.inputs]
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(
    json.dumps(best, separators=(",", ":")) + "\n", encoding="utf-8"
  )
  temporary.replace(args.output)
  print(json.dumps({"quality": quality(best), "output": str(args.output)}))


if __name__ == "__main__":
  main()

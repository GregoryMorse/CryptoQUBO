#!/usr/bin/env python3
"""Promote recovered fully coupled 4x2 cells into the gadget catalog."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_joint_dyadic_vector_cell import verify_cell  # noqa: E402


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("records", type=Path, nargs="+")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  best = {}
  sources = []
  for path in args.records:
    payload = json.loads(path.read_text(encoding="utf-8"))
    sources.append(str(path))
    for cell in payload.get("local_cell_records", []):
      words = tuple(map(int, cell["truth_words"]))
      coefficients = tuple(map(int, cell["coefficients"]))
      verify_cell(words, coefficients, 4, 2)
      code = sum(word << (2 * pattern) for pattern, word in enumerate(words))
      record = {
        "truth_code": code, "truth_words": list(words),
        "coefficient_vector": list(coefficients),
        "maximum_absolute_coefficient": max(map(abs, coefficients)),
        "nnz": sum(value != 0 for value in coefficients),
        "l1_norm": sum(map(abs, coefficients)), "verified": True,
      }
      score = (
        record["maximum_absolute_coefficient"], record["nnz"],
        record["l1_norm"], tuple(coefficients),
      )
      incumbent = best.get(words)
      if incumbent is None or score < incumbent[0]:
        best[words] = score, record

  cells = sorted(
    (entry[1] for entry in best.values()),
    key=lambda record: (
      record["maximum_absolute_coefficient"], record["nnz"],
      record["l1_norm"], record["truth_code"],
    ),
  )
  payload = {
    "format": "cryptoqubo.fully-coupled-vector4x2-gadgets.v1",
    "input_count": 4, "output_count": 2,
    "source_records": sources, "cell_count": len(cells), "cells": cells,
    "scope_note": (
      "Observed exact cells from the shared residual Benders search; this is "
      "not a complete census of fully coupled 4-input/2-output cells."
    ),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)

  summary = [
    "# Fully coupled 4-input/2-output zero-auxiliary QUBO gadgets",
    "# truth_code outputs maxQ nnz L1 coefficients",
  ]
  summary.extend(
    f"code={cell['truth_code']} outputs={tuple(cell['truth_words'])} "
    f"maxQ={cell['maximum_absolute_coefficient']} nnz={cell['nnz']} "
    f"L1={cell['l1_norm']} Q={tuple(cell['coefficient_vector'])}"
    for cell in cells
  )
  text_path = args.output.with_suffix(".txt")
  text_temporary = text_path.with_suffix(text_path.suffix + ".tmp")
  text_temporary.write_text("\n".join(summary) + "\n", encoding="utf-8")
  text_temporary.replace(text_path)
  print(json.dumps({"cell_count": len(cells), "output": str(args.output)}))


if __name__ == "__main__":
  main()

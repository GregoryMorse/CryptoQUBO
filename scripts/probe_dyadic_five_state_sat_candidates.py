#!/usr/bin/env python3
"""Probe pre-generated r=10 transversals with the exact separator oracle."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import qubo_features  # noqa: E402
from scripts.search_dyadic_five_state_transversal_benders import (  # noqa: E402
  _oracle,
  _setup,
)


def probe(args):
  started = time.monotonic()
  payload = json.loads(args.input.read_text(encoding="utf-8"))
  if payload.get("format") != "cryptoqubo.dyadic-five-state-sat-candidates.v1":
    raise ValueError("input is not a transversal candidate bank")
  (_source, offset, weights, bits, features, margins,
   labels, _inherited, packed) = _setup()
  tested = infeasible = unknown = 0
  cuts = []
  hit = None
  for ordinal, raw_choices in enumerate(payload["candidates"]):
    if ordinal % args.shard_count != args.shard_index:
      continue
    if time.monotonic() - started >= args.timeout:
      break
    choices = tuple(map(int, raw_choices))
    status, coefficients, core = _oracle(
      bits, features, margins, labels, packed, choices,
      min(args.per_candidate_timeout,
          args.timeout - (time.monotonic() - started)),
    )
    tested += 1
    if status == "unknown":
      unknown += 1
      continue
    if status == "infeasible":
      infeasible += 1
      cuts.append({"candidate_ordinal": ordinal, "rows": list(core),
                   "choices": [choices[row] for row in core]})
      continue
    for index, row_bits in enumerate(bits):
      energy = sum(c * f for c, f in zip(
        coefficients, qubo_features(tuple(map(int, row_bits))),
      ))
      if energy < int(margins[index]):
        raise AssertionError("complete-cube margin failure")
    hit = {
      "candidate_ordinal": ordinal,
      "selected_labels": [labels[row][selected]
                          for row, selected in enumerate(choices)],
      "coefficients": list(coefficients),
      "maximum_absolute_coefficient": max(map(abs, coefficients)),
      "nnz": sum(value != 0 for value in coefficients),
    }
    break
  return {
    "format": "cryptoqubo.dyadic-five-state-sat-probe.v1",
    "status": "sat" if hit else "unknown", "verified": hit is not None,
    "variables": 23, "decoder_offset": offset,
    "decoder_weights": list(weights), "input": str(args.input),
    "shard_index": args.shard_index, "shard_count": args.shard_count,
    "tested": tested, "infeasible": infeasible, "unknown": unknown,
    "cuts": cuts, "elapsed_seconds": time.monotonic() - started,
    "result": hit,
  }


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--input", type=Path, required=True)
  parser.add_argument("--timeout", type=float, default=300)
  parser.add_argument("--per-candidate-timeout", type=float, default=10)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  result = probe(args)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: result[key] for key in (
    "status", "verified", "shard_index", "tested", "infeasible",
    "unknown", "elapsed_seconds",
  )}))


if __name__ == "__main__":
  main()

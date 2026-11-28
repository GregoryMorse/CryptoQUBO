#!/usr/bin/env python3
"""Combine independent remainder-state graph-feasibility samples."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("sources", type=Path, nargs="+")
  parser.add_argument("--confidence", type=float, default=0.95)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not 0.0 < args.confidence < 1.0:
    raise ValueError("confidence must lie strictly between zero and one")

  payloads = [
    json.loads(path.read_text(encoding="utf-8")) for path in args.sources
  ]
  keys = ("modulus", "target", "left_basis", "right_basis")
  reference = {key: payloads[0][key] for key in keys}
  if any({key: payload[key] for key in keys} != reference
         for payload in payloads[1:]):
    raise ValueError("sample shards describe different problems")
  tested = sum(int(payload["tested_samples"]) for payload in payloads)
  hits = sum(int(payload["graph_feasible_samples"]) for payload in payloads)
  indeterminate = sum(
    int(payload["indeterminate_samples"]) for payload in payloads
  )
  if hits:
    upper = None
    upper_method = "not computed for nonzero hits"
  else:
    alpha = 1.0 - args.confidence
    upper = 1.0 - alpha ** (1.0 / tested)
    upper_method = "exact one-sided binomial upper bound for zero successes"
  result = {
    "format": "cryptoqubo.remainder-state-uniform-graph-summary.v1",
    **reference,
    "source_files": [str(path) for path in args.sources],
    "independent_shards": len(payloads),
    "tested_samples": tested,
    "graph_feasible_samples": hits,
    "indeterminate_samples": indeterminate,
    "observed_hit_rate": hits / tested,
    "confidence": args.confidence,
    "graph_feasible_rate_upper_bound": upper,
    "equivalent_minimum_one_in": None if upper is None else 1.0 / upper,
    "bound_method": upper_method,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(result, indent=2))


if __name__ == "__main__":
  main()

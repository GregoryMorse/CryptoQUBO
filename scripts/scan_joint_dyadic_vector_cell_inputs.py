#!/usr/bin/env python3
"""Exhaust all input windows for one joint dyadic vector-cell cut."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_joint_dyadic_vector_cell import _seed_case, search


def _write(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def scan(
    seed: Path, coefficient_bound: int, per_window_timeout: float,
    total_timeout: float, threads: int, output: Path,
    removal_index: int | None = None,
    integer_qubo: bool = False,
) -> dict:
  case = _seed_case(seed, removal_index)
  input_count = len(case["input_indices"])
  windows = tuple(itertools.combinations(
    range(len(case["survivors"])), input_count,
  ))
  started = time.monotonic()
  decisions = []
  result = None
  for number, selected in enumerate(windows):
    if total_timeout and time.monotonic() - started >= total_timeout:
      break
    decision = search(
      seed, coefficient_bound, per_window_timeout, threads,
      input_indices_override=selected, output_flag=False,
      removal_index_override=removal_index,
      integer_qubo=integer_qubo,
    )
    decisions.append({
      "window_number": number,
      "input_indices": list(selected),
      "input_names": [case["survivors"][index].name for index in selected],
      "status": decision["status"],
      "node_count": decision["node_count"],
      "seconds": decision["seconds"],
    })
    if decision["verified"]:
      result = decision
      break
    checkpoint = {
      "format": "cryptoqubo.joint-dyadic-vector-input-scan.v1",
      "status": "running",
      "verified": False,
      "seed": str(seed),
      "removal_index": case["removal_index"],
      "coefficient_bound": coefficient_bound,
      "qubo_domain": "integer" if integer_qubo else "continuous_rational",
      "total_windows": len(windows),
      "completed_windows": len(decisions),
      "seconds": time.monotonic() - started,
      "decisions": decisions,
      "result": None,
    }
    _write(output, checkpoint)
  completed = len(decisions) == len(windows)
  unknowns = sum(decision["status"] == "unknown" for decision in decisions)
  payload = {
    "format": "cryptoqubo.joint-dyadic-vector-input-scan.v1",
    "status": "sat" if result is not None else (
      "exhausted" if completed and not unknowns else (
        "completed_with_unknown" if completed else "timeout"
      )
    ),
    "verified": result is not None,
    "seed": str(seed),
    "removal_index": case["removal_index"],
    "coefficient_bound": coefficient_bound,
    "qubo_domain": "integer" if integer_qubo else "continuous_rational",
    "total_windows": len(windows),
    "completed_windows": len(decisions),
    "unknown_windows": unknowns,
    "seconds": time.monotonic() - started,
    "decisions": decisions,
    "result": result,
  }
  _write(output, payload)
  return payload


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--seed", type=Path, required=True)
  parser.add_argument("--coefficient-bound", type=int, default=64)
  parser.add_argument("--per-window-timeout", type=float, default=30.0)
  parser.add_argument("--total-timeout", type=float, default=900.0)
  parser.add_argument("--threads", type=int, default=2)
  parser.add_argument("--removal-index", type=int)
  parser.add_argument("--integer-qubo", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = scan(
    args.seed, args.coefficient_bound, args.per_window_timeout,
    args.total_timeout, args.threads, args.output,
    args.removal_index,
    args.integer_qubo,
  )
  print(json.dumps({key: payload[key] for key in (
    "status", "verified", "total_windows", "completed_windows", "seconds",
  )}))


if __name__ == "__main__":
  main()

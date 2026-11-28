#!/usr/bin/env python3
"""Scan a portfolio of nonlinear representative charts for a compact lift.

The compact modulus-256 radix has four left representations and one right
representation of every odd residue.  Two Boolean selector functions choose
the left word.  This driver tests every requested selector-function pair by
running the exact continuous Hensel-shell filter.  A hit is only a candidate:
both the parent and child integer max-Q=2 separators must then be exactified.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.generate_dyadic_selector_parent import (
  CATALOG, representations, selector,
)
from scripts.scan_dyadic512_hensel_state_shells import scan


def selector_specs(parameter_bits: int) -> tuple[str, ...]:
  specs = ["0", "1"]
  specs.extend(f"bit:{index}" for index in range(parameter_bits))
  specs.extend(
    "xor:" + ",".join(map(str, indices))
    for indices in itertools.combinations(range(parameter_bits), 2)
  )
  specs.extend(
    "majority:" + ",".join(map(str, indices))
    for indices in itertools.combinations(range(parameter_bits), 3)
  )
  return tuple(specs)


def parent_payload(
    modulus: int, first: str, second: str, *, baseline_catalog: bool = False,
) -> dict:
  entries = json.loads(CATALOG.read_text(encoding="utf-8"))["entries"]
  entry = next(
    row for row in entries
    if int(row["modulus"]) == modulus and int(row["target"]) == 1
  )
  left = tuple(map(int, entry["left_basis"]))
  right = tuple(map(int, entry["right_basis"]))
  left_words = representations(left, modulus)
  right_words = representations(right, modulus)
  left_count = {len(words) for words in left_words.values()}
  right_count = {len(words) for words in right_words.values()}
  if left_count != {4} or right_count != {1}:
    raise ValueError(
      f"portfolio requires 4x1 redundant representations, got "
      f"{left_count}x{right_count}"
    )
  left_spec = f"{first};{second}"
  baseline = {}
  if baseline_catalog:
    for left_word, _right_word, auxiliary in entry["zero_minterms"]:
      if int(auxiliary):
        raise ValueError("baseline catalog leaf is not auxiliary-free")
      word = tuple(
        (int(left_word) >> index) & 1 for index in range(len(left))
      )
      residue = sum(
        weight * bit for weight, bit in zip(left, word)
      ) % modulus
      baseline[residue] = left_words[residue].index(word)
    if len(baseline) != modulus // 2:
      raise ValueError("baseline catalog chart does not cover every unit")
  rows = []
  witnesses = []
  for residue in range(1, modulus, 2):
    inverse = pow(residue, -1, modulus)
    choice = selector(left_spec, residue, 4)
    if baseline_catalog:
      choice ^= baseline[residue]
    left_word = left_words[residue][choice]
    right_word = right_words[inverse][0]
    row = (*left_word, *right_word)
    rows.append(list(row))
    witnesses.append([[residue, inverse], list(row), []])
  return {
    "format": "cryptoqubo.dyadic-selector-parent.v1",
    "status": "candidate",
    "modulus": modulus,
    "target": 1,
    "left_basis": list(left),
    "right_basis": list(right),
    "left_selector": left_spec,
    "selector_interpretation": (
      "xor perturbation of active catalog chart"
      if baseline_catalog else "absolute sorted-word selector"
    ),
    "right_selector": "0",
    "zero_rows": rows,
    "candidate_zero_witnesses": witnesses,
  }


def atomic_json(path: Path, payload: dict) -> None:
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--modulus", type=int, default=256)
  parser.add_argument("--parameter-bits", type=int, default=7)
  parser.add_argument("--shard-index", type=int, required=True)
  parser.add_argument("--shard-count", type=int, required=True)
  parser.add_argument("--output-directory", type=Path, required=True)
  parser.add_argument(
    "--baseline-catalog", action="store_true",
    help="XOR both selector bits into the verified active catalog chart",
  )
  args = parser.parse_args()
  if not 0 <= args.shard_index < args.shard_count:
    parser.error("require 0 <= shard-index < shard-count")
  specs = selector_specs(args.parameter_bits)
  pairs = tuple(itertools.product(specs, repeat=2))
  assigned = tuple(enumerate(pairs))[args.shard_index::args.shard_count]
  shard_directory = args.output_directory / f"shard_{args.shard_index:03d}"
  shard_directory.mkdir(parents=True, exist_ok=True)
  started = time.perf_counter()
  counts: dict[str, int] = {}
  hits = []
  for number, (first, second) in assigned:
    record_path = shard_directory / f"candidate_{number:04d}.json"
    if record_path.exists():
      previous = json.loads(record_path.read_text(encoding="utf-8"))
      previous_status = str(previous.get("status", "unknown"))
      counts[previous_status] = counts.get(previous_status, 0) + 1
      if previous.get("feasible"):
        hits.append(previous)
      continue
    parent = parent_payload(
      args.modulus, first, second, baseline_catalog=args.baseline_catalog,
    )
    with tempfile.TemporaryDirectory(dir=shard_directory) as temporary:
      parent_path = Path(temporary) / "parent.json"
      parent_path.write_text(json.dumps(parent), encoding="utf-8")
      result = scan(
        shard_index=0, shard_count=1, coefficient_bound=None,
        parent_certificate=parent_path,
      )
    status = "feasible_unbounded" if result["feasible"] else (
      "unknown" if result["status_counts"].get("unknown") else "infeasible"
    )
    bounded = None
    if result["feasible"]:
      with tempfile.TemporaryDirectory(dir=shard_directory) as temporary:
        parent_path = Path(temporary) / "parent.json"
        parent_path.write_text(json.dumps(parent), encoding="utf-8")
        bounded = scan(
          shard_index=0, shard_count=1, coefficient_bound=2,
          parent_certificate=parent_path,
        )
      if bounded["feasible"]:
        status = "feasible_q2"
    counts[status] = counts.get(status, 0) + 1
    record = {
      "number": number,
      "selectors": [first, second],
      "status": status,
      "status_counts": result["status_counts"],
      "affine_shell_rank": result["affine_shell_rank"],
      "charts_tested": result["charts_tested"],
      "elapsed_seconds": result["elapsed_seconds"],
      "feasible": result["feasible"],
      "bounded_q2_status_counts": (
        bounded["status_counts"] if bounded is not None else None
      ),
      "bounded_q2_feasible": (
        bounded["feasible"] if bounded is not None else []
      ),
    }
    atomic_json(record_path, record)
    if result["feasible"]:
      atomic_json(shard_directory / f"parent_{number:04d}.json", parent)
      hits.append(record)
  summary = {
    "format": "cryptoqubo.dyadic-selector-parent-portfolio.v1",
    "modulus": args.modulus,
    "selector_functions": len(specs),
    "baseline_catalog": args.baseline_catalog,
    "total_pairs": len(pairs),
    "shard_index": args.shard_index,
    "shard_count": args.shard_count,
    "assigned": len(assigned),
    "status_counts": counts,
    "hits": hits,
    "elapsed_seconds": time.perf_counter() - started,
  }
  atomic_json(shard_directory / "summary.json", summary)
  print(json.dumps(summary))


if __name__ == "__main__":
  main()

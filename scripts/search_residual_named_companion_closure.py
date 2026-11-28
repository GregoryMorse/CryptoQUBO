#!/usr/bin/env python3
"""Test compact analytic companion families against residual vector cells."""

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

from scripts.search_joint_dyadic_vector_cell import (  # noqa: E402
  exact_cell_separator, verify_cell,
)
from scripts.run_residual_composite_seed_portfolio import (  # noqa: E402
  _candidate_codes, _columns, _majority_candidate_codes,
)


def _input_columns() -> tuple[int, ...]:
  return tuple(
    sum(((word >> bit) & 1) << word for word in range(64))
    for bit in range(6)
  )


def analytic_companions() -> dict[int, list[str]]:
  """Return complement-canonical affine and symmetric six-input functions."""
  inputs = _input_columns()
  result: dict[int, list[str]] = {}
  for subset in range(1 << 6):
    code = 0
    for bit, column in enumerate(inputs):
      if (subset >> bit) & 1:
        code ^= column
    result.setdefault(code, []).append(f"affine_xor_mask_{subset}")
  # Fix f(0)=0; output complementation is a safe exposed-coordinate gauge.
  for profile in range(1 << 6):
    code = sum(
      (((profile >> (word.bit_count() - 1)) & 1)
       if word.bit_count() else 0) << word
      for word in range(64)
    )
    result.setdefault(code, []).append(f"symmetric_profile_{profile}")
  return result


def scalar_technology_companions() -> dict[int, list[str]]:
  result = analytic_companions()
  for name, code in _columns().items():
    result.setdefault(min(code, code ^ ((1 << 64) - 1)), []).append(name)
  for family in (_candidate_codes(), _majority_candidate_codes()):
    for code, names in family.items():
      result.setdefault(code, []).extend(names)
  return result


def scalar4_catalog_companions(catalog_dir: Path) -> dict[int, list[str]]:
  cell_codes = []
  for path in sorted(catalog_dir.glob("shard_*.json")):
    payload = json.loads(path.read_text(encoding="utf-8"))
    cell_codes.extend(int(cell["truth_code"]) for cell in payload["cells"])
  if not cell_codes:
    raise ValueError(f"no four-input scalar cells found in {catalog_dir}")
  base = _columns()
  full = (1 << 64) - 1
  result: dict[int, list[str]] = {}
  for names in itertools.combinations(tuple(base), 4):
    selected = tuple(base[name] for name in names)
    for cell_code in cell_codes:
      code = 0
      for word in range(64):
        pattern = sum(
          ((column >> word) & 1) << bit
          for bit, column in enumerate(selected)
        )
        code |= ((cell_code >> pattern) & 1) << word
      code = min(code, code ^ full)
      result.setdefault(code, [
        f"scalar4_{cell_code}_on_{'_'.join(names)}",
      ])
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("target", type=Path)
  parser.add_argument("manifest", type=Path)
  parser.add_argument(
    "--companion-family",
    choices=("analytic", "complete-scalar-3input", "complete-scalar-4input"),
    default="analytic",
  )
  parser.add_argument("--scalar4-catalog-dir", type=Path)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not 0 <= args.shard_index < args.shard_count:
    parser.error("invalid shard index/count")

  residual_source = json.loads(args.target.read_text(encoding="utf-8"))
  residual = int(residual_source["first_support_gauge_truth_candidates"][0]["truth_code"])
  pair_source = json.loads(args.manifest.read_text(encoding="utf-8"))
  pairs = pair_source["candidate_manifest"]
  if args.companion_family == "analytic":
    companions = analytic_companions()
  elif args.companion_family == "complete-scalar-3input":
    companions = scalar_technology_companions()
  else:
    if args.scalar4_catalog_dir is None:
      parser.error("--scalar4-catalog-dir is required for the four-input family")
    companions = scalar4_catalog_companions(args.scalar4_catalog_dir)
  tasks = [
    (pair_index, pair, code, names)
    for pair_index, pair in enumerate(pairs)
    for code, names in sorted(companions.items())
    if code not in {residual, *map(int, pair["output_truth_codes"])}
  ]
  selected = tasks[args.shard_index::args.shard_count]
  hits = []
  started = time.monotonic()
  for position, (pair_index, pair, companion, names) in enumerate(selected, 1):
    first, second = map(int, pair["output_truth_codes"])
    truth_words = tuple(
      ((residual >> word) & 1)
      | (((first >> word) & 1) << 1)
      | (((second >> word) & 1) << 2)
      | (((companion >> word) & 1) << 3)
      for word in range(64)
    )
    coefficients = exact_cell_separator(truth_words, 6, 4)
    if coefficients is not None:
      verify_cell(truth_words, coefficients, 6, 4)
      hit = {
        "pair_index": pair_index, "pair": pair,
        "companion_truth_code": companion, "companion_names": names,
        "truth_words": list(truth_words), "coefficients": list(coefficients),
        "max_abs_coefficient": max(map(abs, coefficients)),
        "nnz": sum(value != 0 for value in coefficients),
      }
      hits.append(hit)
      print("SAT " + json.dumps(hit), flush=True)
    if position % 100 == 0:
      print(json.dumps({"processed": position, "hits": len(hits)}), flush=True)

  payload = {
    "format": "cryptoqubo.dyadic-residual-named-companion-closure.v1",
    "target": str(args.target), "manifest": str(args.manifest),
    "pair_count": len(pairs), "analytic_companion_count": len(companions),
    "companion_family": args.companion_family,
    "global_task_count": len(tasks), "shard_index": args.shard_index,
    "shard_count": args.shard_count, "exact_tasks_tested": len(selected),
    "sat_count": len(hits), "hits": hits,
    "elapsed_seconds": time.monotonic() - started,
    "scope_note": (
      "Complete for complement-canonical affine and symmetric six-input "
      "companions on the supplied two-output-pair manifest only."
    ),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    "tested": len(selected), "sat": len(hits),
    "seconds": payload["elapsed_seconds"],
  }))


if __name__ == "__main__":
  main()

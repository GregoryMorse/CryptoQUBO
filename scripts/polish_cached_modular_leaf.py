#!/usr/bin/env python3
"""Globally polish one verified cached modular product or square leaf.

The radix and variable count are fixed, but representative raw words remain
free.  A verified incumbent from the cache gives Gurobi a feasible start
immediately, making this substantially cheaper than searching thousands of
unrelated radix pairs at a hard coefficient bound.  Support and L1 are polished
separately after this first, decisive coefficient frontier is known.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from scripts.scan_modular_basis_pair_catalog import (
  polish_coefficients,
  verify,
)


def atomic_write(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(
    json.dumps(payload, separators=(",", ":")) + "\n",
    encoding="utf-8",
  )
  temporary.replace(path)


def metrics(coefficients) -> tuple[int, int, int]:
  values = tuple(map(int, coefficients))
  return (
    max(map(abs, values), default=0),
    sum(value != 0 for value in values),
    sum(map(abs, values)),
  )


def input_certificate_sources(path: Path) -> list[dict]:
  """Load standalone, transducer, or compact-square SAT certificates."""
  text = path.read_text(encoding="utf-8")
  stripped = text.lstrip()
  if stripped.startswith("{"):
    parsed = json.loads(text)
    if parsed.get("format") in ("cryptoqubo.compact-square-probe.v1", "cryptoqubo.chart-exchange-probe.v1"):
      return [row for row in parsed.get("certificates", ())
              if row.get("status") == "sat"]
    if parsed.get("format") == "cryptoqubo.weighted-transducer-leaf.v1":
      result = []
      for record in parsed.get("records", ()):
        if record.get("status") != "sat":
          continue
        coefficients = record.get("modular_coefficients")
        if not coefficients:
          coefficients = record.get("coefficients")
        result.append({
          "status": "sat",
          "mode": "product",
          "modulus": int(parsed["modulus"]),
          "target": int(parsed.get("target", 1)),
          "left_basis": record["left_decoder"]["basis"],
          "right_basis": record["right_decoder"]["basis"],
          "auxiliary_bits": int(parsed.get("auxiliary_bits", 0)),
          "coefficients": coefficients,
          "max_abs_coefficient": max(map(abs, coefficients), default=0),
          "nonzero_coefficients": sum(value != 0 for value in coefficients),
          "coefficient_l1": sum(map(abs, coefficients)),
        })
      return result
    return [parsed]
  return [
    json.loads(line) for line in text.splitlines() if line.strip()
  ]


def lifted_qubo_features(
    bits: np.ndarray, original_variables: int, *, dtype=np.float64
) -> np.ndarray:
  """Return features in CryptoQUBO's original/auxiliary cache ordering."""
  original = bits[:, :original_variables]
  auxiliary = bits[:, original_variables:]
  columns = [original]
  for first in range(original_variables):
    for second in range(first + 1, original_variables):
      columns.append(
        (original[:, first] * original[:, second])[:, np.newaxis]
      )
  for substitution in range(auxiliary.shape[1]):
    for index in range(original_variables):
      columns.append(
        (original[:, index] * auxiliary[:, substitution])[:, np.newaxis]
      )
  columns.append(auxiliary)
  for first in range(auxiliary.shape[1]):
    for second in range(first + 1, auxiliary.shape[1]):
      columns.append(
        (auxiliary[:, first] * auxiliary[:, second])[:, np.newaxis]
      )
  columns.append(np.ones((len(bits), 1), dtype=np.int8))
  return np.concatenate(columns, axis=1).astype(dtype,copy=False)


def lifted_relation_rows(
    modulus: int,
    target: int,
    left_basis: tuple[int, ...],
    right_basis: tuple[int, ...],
    bits: np.ndarray,
    mode: str = "product",
    left_offset: int = 0,
    right_offset: int = 0,
):
  """Group every valid original representative across every auxiliary word."""
  from collections import defaultdict

  left_width = len(left_basis)
  original_variables = left_width + len(right_basis)
  original = bits[:, :original_variables]
  left = left_offset + original[:, :left_width] @ np.asarray(left_basis, dtype=np.int64)
  right = right_offset + original[:, left_width:] @ np.asarray(right_basis, dtype=np.int64)
  left %= modulus
  right %= modulus
  if mode == "product":
    valid_mask = left * right % modulus == target % modulus
  elif mode == "square":
    valid_mask = left * left % modulus == right
  else:
    raise ValueError(f"unsupported mode {mode!r}")
  valid_rows = np.flatnonzero(valid_mask)
  grouped = defaultdict(list)
  for row in valid_rows:
    grouped[(int(left[row]), int(right[row]))].append(int(row))
  return (
    valid_rows,
    [np.asarray(rows, dtype=np.int64) for rows in grouped.values()],
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int, nargs="?")
  parser.add_argument("--mode", choices=("product", "square"), default="product")
  parser.add_argument(
    "--input", type=Path,
    help="polish the first SAT JSON/JSONL certificate instead of the cache",
  )
  parser.add_argument(
    "--certificate-index", type=int,
    help="select a specific SAT source instead of the smallest best source",
  )
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--timeout", type=float, default=600)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument(
    "--stop-at", type=int, default=8,
    help="return immediately after finding max |Q| at or below this value",
  )
  parser.add_argument(
    "--full", action="store_true",
    help="also optimize support and L1 after the max-|Q| stage",
  )
  parser.add_argument('--fixed-chart', action='store_true',
                      help='fix one incumbent zero per semantic; faster, but not global chart optimality')
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if args.timeout <= 0 or args.threads <= 0 or args.stop_at < 0:
    parser.error("timeout/threads must be positive and stop-at nonnegative")
  if args.certificate_index is not None and (
      args.input is None or args.certificate_index < 0):
    parser.error("certificate-index requires --input and a nonnegative index")

  if args.input is not None:
    records = input_certificate_sources(args.input)
    sources = [row for row in records if row.get("status") == "sat"]
    if not sources:
      parser.error(f"no SAT certificate in {args.input}")
    if args.certificate_index is not None and args.certificate_index >= len(sources):
      parser.error("certificate-index is outside the SAT source list")
    source = sources[args.certificate_index] if args.certificate_index is not None else min(
      sources,
      key=lambda row: (
        len(row["left_basis"]) + len(row["right_basis"])
        + int(row.get("auxiliary_bits", 0)),
        int(row.get("max_abs_coefficient", metrics(row["coefficients"])[0])),
        int(row.get("nonzero_coefficients", metrics(row["coefficients"])[1])),
        int(row.get("coefficient_l1", metrics(row["coefficients"])[2])),
      ),
    )
    modulus = int(source["modulus"])
    mode = str(source.get("mode", args.mode))
    target = (
      0 if mode == "square"
      else int(source.get("target", args.target)) % modulus
    )
    auxiliary_bits = int(source.get("auxiliary_bits", 0))
    left = tuple(map(int, source["left_basis"]))
    right = tuple(map(int, source["right_basis"]))
    original = tuple(map(int, source["coefficients"]))
    left_offset = int(source.get('left_offset',0)) % modulus
    right_offset = int(source.get('right_offset',0)) % modulus
  else:
    if args.modulus is None:
      parser.error("provide modulus or --input")
    modulus = args.modulus
    target = args.target % modulus
    soldict = load_modular_cache(args.cache)
    mode = args.mode
    key = (
      (modulus, -1, True)
      if mode == "square"
      else (modulus, target, False)
    )
    if key not in soldict:
      parser.error(f"no cached product leaf for {key}")
    entry = soldict[key]
    left = tuple(map(int, entry[2]))
    right = tuple(map(int, entry[4] if mode == "square" else entry[3]))
    original = tuple(map(int, entry[6]))
    auxiliary_bits = len(entry[7])
    left_offset = right_offset = 0
  original_variables = len(left) + len(right)
  variable_count = original_variables + auxiliary_bits
  words = np.arange(1 << variable_count, dtype=np.uint64)
  shifts = np.arange(variable_count, dtype=np.uint64)
  bits = ((words[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  features = lifted_qubo_features(bits, original_variables)
  valid_rows, groups = lifted_relation_rows(
    modulus, target, left, right, bits, mode,left_offset,right_offset
  )
  if not verify(features, valid_rows, groups, list(original)):
    raise AssertionError("cached incumbent failed exhaustive verification")
  polish_groups = groups
  selected = []
  if args.fixed_chart:
    energies = features @ np.asarray(original, dtype=np.float64)
    selected = [int(group[np.flatnonzero(energies[group] == 0)[0]]) for group in groups]
    polish_groups = [np.asarray([word], dtype=np.int64) for word in selected]

  try:
    import gurobipy as gp
    env = gp.Env(empty=True)
    env.setParam("OutputFlag", 0)
    env.start()
  except ImportError as error:
    raise SystemExit("gurobipy is required") from error
  try:
    polished, polish = polish_coefficients(
      env,
      features,
      valid_rows,
      polish_groups,
      list(original),
      max(map(abs, original)),
      args.timeout,
      args.seed,
      threads=args.threads,
      max_only=not args.full,
      stop_at=None if args.full else args.stop_at,
    )
  finally:
    env.dispose()
  if not verify(features, valid_rows, groups, polished):
    raise AssertionError("polished certificate failed exhaustive verification")

  payload = {
    "status": "sat",
    "mode": mode,
    "modulus": modulus,
    "target": target,
    "left_basis": left,
    "right_basis": right,
    "left_offset": left_offset,
    "right_offset": right_offset,
    "auxiliary_bits": auxiliary_bits,
    "coefficients": polished,
    "max_abs_coefficient": metrics(polished)[0],
    "nonzero_coefficients": metrics(polished)[1],
    "coefficient_l1": metrics(polished)[2],
    "polish": polish,
    "polish_scope": 'fixed-incumbent-chart' if args.fixed_chart else 'all-representative-charts-at-fixed-radices',
    "selected_words": selected,
    "polish_quality_before": metrics(original),
    "polish_quality_after": metrics(polished),
  }
  atomic_write(args.output, payload)
  print(json.dumps({
    "modulus": modulus,
    "before": metrics(original),
    "after": metrics(polished),
    "polish": polish,
    "output": str(args.output),
  }), flush=True)


if __name__ == "__main__":
  main()

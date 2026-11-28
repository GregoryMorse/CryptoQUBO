#!/usr/bin/env python3
"""Lift the catalog p=19 transition XAG to p=23 by one state bit."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.scan_modular_basis_pair_catalog import relation_rows, verify
from scripts.search_cyclic_shift_transversal import primitive_roots, word
from scripts.search_p23_compact_maxq2_radices import make_features, solve_fixed_forest


def solve_modular(matrix: np.ndarray, target: np.ndarray, prime: int):
  a = np.column_stack((matrix, target)).astype(np.int64) % prime
  rows, columns = matrix.shape
  pivot_columns = []
  row = 0
  for column in range(columns):
    pivot = next((index for index in range(row, rows) if a[index, column]), None)
    if pivot is None:
      continue
    a[[row, pivot]] = a[[pivot, row]]
    a[row] = a[row] * pow(int(a[row, column]), -1, prime) % prime
    for index in range(rows):
      if index != row and a[index, column]:
        a[index] = (a[index] - a[index, column] * a[row]) % prime
    pivot_columns.append(column)
    row += 1
  if any(not np.any(a[index, :columns]) and a[index, columns]
         for index in range(row, rows)):
    return None
  if len(pivot_columns) != columns:
    return None
  solution = np.zeros(columns, dtype=np.int64)
  for index, column in enumerate(pivot_columns):
    solution[column] = a[index, columns]
  return tuple(map(int, solution))


def parity(signals, support):
  return sum(signals[index] for index in support) & 1


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--wall-time", type=float, default=1200.0)
  parser.add_argument("--separator-timeout", type=float, default=1.0)
  parser.add_argument("--seed", type=int, default=20260812)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not 0 <= args.shard_index < args.shard_count:
    parser.error("invalid shard index")
  source_path = ROOT / "research_results/maxq2_tournament/transition_xag_p19_left.json"
  source = json.loads(source_path.read_text(encoding="utf-8"))
  xag = source["transition_xag"]
  if xag["input_count"] != 5 or xag["gate_count"] != 3:
    raise ValueError("expected the audited five-input/three-gate p19 machine")

  # Inserting input x5 shifts old gate indices 5,6,7 to 6,7,8.
  remap = lambda support: tuple(index if index < 5 else index + 1
                                for index in support)
  gate_supports = tuple(
    tuple(remap(fanin) for fanin in gate) for gate in xag["gate_supports"]
  )
  output_supports = tuple(remap(support) for support in xag["output_supports"])
  affine_forms = tuple(
    [("gate", gate, fanin, gate_supports[gate][fanin])
     for gate in range(3) for fanin in range(2)]
    + [("output", output, 0, output_supports[output])
       for output in range(5)]
  )
  assert len(affine_forms) == 11

  prime = 23
  order = 22
  roots = primitive_roots(prime)
  cube_bits, features = make_features(12)
  import gurobipy as gp
  env = gp.Env(empty=True)
  env.setParam("OutputFlag", 0)
  env.setParam("Threads", 1)
  env.start()
  started = time.monotonic()
  templates = cycles = labelable = separator_unsat = separator_timeout = 0
  seen_radices = set()
  try:
    for toggle_mask in range(1 << len(affine_forms)):
      if toggle_mask % args.shard_count != args.shard_index:
        continue
      if time.monotonic() - started >= args.wall_time:
        break
      gates = [[list(fanin) for fanin in gate] for gate in gate_supports]
      outputs = [list(support) for support in output_supports]
      for index, (kind, first, second, _support) in enumerate(affine_forms):
        if toggle_mask & (1 << index):
          target = gates[first][second] if kind == "gate" else outputs[first]
          target.append(5)
      for sixth_mask in range(1, 1 << 9):
        templates += 1
        mapping = []
        for state_number in range(64):
          signals = [(state_number >> bit) & 1 for bit in range(6)]
          for gate in gates:
            signals.append(parity(signals, gate[0]) & parity(signals, gate[1]))
          next_bits = [parity(signals, support) for support in outputs]
          next_bits.append(parity(signals, tuple(
            index for index in range(9) if sixth_mask & (1 << index)
          )))
          mapping.append(word(np.asarray(next_bits, dtype=np.int8)))
        visited_cycles = set()
        for start in range(1, 64):
          orbit = []
          current = start
          while current not in orbit and len(orbit) <= order:
            orbit.append(current)
            current = mapping[current]
          if len(orbit) != order or current != start:
            continue
          canonical = min(tuple(orbit[index:] + orbit[:index])
                          for index in range(order))
          if canonical in visited_cycles:
            continue
          visited_cycles.add(canonical)
          cycles += 1
          state_matrix = np.asarray([
            [(state >> bit) & 1 for bit in range(6)] for state in orbit
          ], dtype=np.int8)
          for root in roots:
            target = np.asarray([pow(root, exponent, prime)
                                 for exponent in range(order)], dtype=np.int64)
            radix = solve_modular(state_matrix, target, prime)
            if radix is None or 0 in radix:
              continue
            key = tuple(radix)
            if key in seen_radices:
              continue
            seen_radices.add(key)
            labelable += 1
            representatives = tuple(
              orbit[exponent] + (orbit[(-exponent) % order] << 6)
              for exponent in range(order)
            )
            valid_rows, groups = relation_rows(
              prime, radix, radix, "product", 1, cube_bits,
            )
            status, coefficients, seconds = solve_fixed_forest(
              env, features, valid_rows, representatives,
              coefficient_bound=2, timeout=args.separator_timeout,
              seed=args.seed + labelable,
            )
            if status == "unsat":
              separator_unsat += 1
            elif status == "timeout":
              separator_timeout += 1
            else:
              if not verify(features, valid_rows, groups, coefficients):
                raise RuntimeError("lifted certificate failed verification")
              payload = {
                "status": "sat", "prime": prime, "target": 1,
                "primitive_root": root,
                "left_basis": list(radix), "right_basis": list(radix),
                "variables": 12, "auxiliary_variables": 0,
                "max_abs_coefficient": max(map(abs, coefficients)),
                "coefficients": coefficients, "zero_rows": representatives,
                "source_transition": str(source_path),
                "toggle_mask": toggle_mask, "sixth_output_mask": sixth_mask,
                "orbit": orbit, "templates_tested": templates,
                "cycles_found": cycles, "labelable_cycles": labelable,
                "verified": True, "separator_seconds": seconds,
                "elapsed_seconds": time.monotonic() - started,
              }
              args.output.parent.mkdir(parents=True, exist_ok=True)
              args.output.write_text(json.dumps(payload, indent=2) + "\n",
                                     encoding="utf-8")
              print(json.dumps(payload, indent=2), flush=True)
              return
        if templates % 10000 == 0:
          print(f"templates={templates} cycles={cycles} labelable={labelable} "
                f"unsat={separator_unsat} timeout={separator_timeout}", flush=True)
  finally:
    env.dispose()
  payload = {
    "status": "not_found", "prime": prime, "variables": 12,
    "templates_tested": templates, "cycles_found": cycles,
    "labelable_cycles": labelable, "distinct_radices": len(seen_radices),
    "separator_unsat": separator_unsat,
    "separator_timeout": separator_timeout,
    "verified": False, "elapsed_seconds": time.monotonic() - started,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(payload, indent=2))


if __name__ == "__main__":
  main()

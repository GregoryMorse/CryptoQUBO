#!/usr/bin/env python3
"""SAT/Farkas search for one latent state above a modular quotient scaffold."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import itertools
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.refinement_cegar_qubo import (
  OneBitRefinementConflict,
  synthesize_one_bit_refinement_qubo,
)
from compiler.trade_qubo import octahedral_trade_hyperedges


def _bounded_weights(maximum: int) -> tuple[int, ...]:
  if maximum <= 0:
    return ()
  width = maximum.bit_length()
  prefix = tuple(1 << bit for bit in range(width - 1))
  return prefix + (maximum - sum(prefix),)


def _encode(value: int, weights: tuple[int, ...]) -> tuple[int, ...]:
  if not weights:
    return ()
  prefix = sum(weights[:-1])
  final = int(value > prefix)
  remainder = value - final * weights[-1]
  result = tuple((remainder >> bit) & 1
                 for bit in range(len(weights) - 1)) + (final,)
  if sum(bit * weight for bit, weight in zip(result, weights)) != value:
    raise AssertionError("bounded quotient encoding failed")
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--time-limit", type=float, default=1800.0)
  parser.add_argument("--maximum-iterations", type=int, default=100_000)
  parser.add_argument("--cut-batch-size", type=int, default=8192)
  parser.add_argument("--sparse-ray-trials", type=int, default=0)
  parser.add_argument("--sparse-ray-seed", type=int, default=31_031)
  parser.add_argument("--expand-unit-circuits", action="store_true")
  parser.add_argument("--output", type=Path)
  parser.add_argument(
    "--state-constraint-source", type=Path, action="append", default=[],
    help="derived sparse-circuit constraints to install before CEGAR",
  )
  parser.add_argument(
    "--state-constraint-dir", type=Path, action="append", default=[],
    help="directory containing constraint_*.json sparse-circuit files",
  )
  parser.add_argument(
    "--include-constraint-swaps", action="store_true",
    help="also install every sparse circuit after swapping x and y",
  )
  parser.add_argument(
    "--circuit-intersection-source", type=Path, action="append", default=[],
    help="circuit-enumerator artifacts whose complete predicates are seeded",
  )
  parser.add_argument(
    "--refinement-conflict-source", type=Path, action="append", default=[],
    help="prior refinement artifacts whose exact learned clauses are resumed",
  )
  parser.add_argument(
    "--fix-catalog-state-source", type=Path,
    help="fix labels marked catalog_constrained in a circuit catalog",
  )
  args = parser.parse_args()

  modulus = int(args.modulus)
  target = int(args.target) % modulus
  width = (modulus - 1).bit_length()
  input_count = 2 * width
  quotient_weights = _bounded_weights(max(0, modulus - 2))
  rows = tuple(itertools.product((0, 1), repeat=input_count))

  def values(row: tuple[int, ...]) -> tuple[int, int]:
    return (
      sum(bit << index for index, bit in enumerate(row[:width])),
      sum(bit << index for index, bit in enumerate(row[width:])),
    )

  predicate = tuple(
    left < modulus and right < modulus and left * right % modulus == target
    for row in rows for left, right in (values(row),)
  )
  care = tuple(
    left < modulus and right < modulus
    for row in rows for left, right in (values(row),)
  )
  quotient_columns = [[] for _ in quotient_weights]
  for row in rows:
    left, right = values(row)
    quotient = min(
      max(0, (left * right - target) // modulus), modulus - 2
    )
    for column, bit in zip(quotient_columns, _encode(quotient, quotient_weights)):
      column.append(bit)
  trades = octahedral_trade_hyperedges(
    predicate, input_count, care_mask=care
  )
  initial_conflicts = []
  fixed_refinement_values = []
  auxiliary_count = len(quotient_weights) + 1

  def semantic_index(left: int, right: int) -> int:
    bits = tuple((left >> bit) & 1 for bit in range(width)) + tuple(
      (right >> bit) & 1 for bit in range(width)
    )
    result = 0
    for bit in bits:
      result = (result << 1) | bit
    return result

  sources = list(args.state_constraint_source)
  for directory in args.state_constraint_dir:
    sources.extend(sorted(directory.glob("constraint_*.json")))
  sources = tuple(dict.fromkeys(path.resolve() for path in sources))
  for source in sources:
    constraint = json.loads(source.read_text(encoding="utf-8"))
    if int(constraint["modulus"]) != modulus:
      raise ValueError(f"constraint {source} has the wrong modulus")
    raw_valid = tuple(tuple(map(int, row)) for row in constraint["valid_pairs"])
    raw_invalid = tuple(
      tuple(map(int, row)) for row in constraint["invalid_pairs"]
    )
    orientations = (
      (False, True) if args.include_constraint_swaps else (False,)
    )
    for swapped in orientations:
      valid = tuple(
        (right, left, quotient) if swapped else (left, right, quotient)
        for left, right, quotient in raw_valid
      )
      invalid = tuple(
        (right, left, quotient) if swapped else (left, right, quotient)
        for left, right, quotient in raw_invalid
      )
      for item in constraint["forbidden_constraints"]:
        upper_mask = int(item["upper_mask"])
        lower_mask = int(item["matching_lower_mask"])
        choices = tuple(
          (semantic_index(left, right), (upper_mask >> index) & 1)
          for index, (left, right, _quotient) in enumerate(valid)
        )
        lower_rows = []
        for index, (left, right, quotient) in enumerate(invalid):
          q_bits = _encode(quotient, quotient_weights)
          q_index = 0
          for bit in q_bits:
            q_index = (q_index << 1) | bit
          state = (lower_mask >> index) & 1
          lower_rows.append(
            (semantic_index(left, right) << auxiliary_count)
            | (q_index << 1) | state
          )
        initial_conflicts.append(OneBitRefinementConflict(
          choices, tuple(lower_rows)
        ))

  for source in args.circuit_intersection_source:
    catalog = json.loads(source.read_text(encoding="utf-8"))
    if int(catalog["modulus"]) != modulus:
      raise ValueError(f"circuit catalog {source} has the wrong modulus")
    for circuit in catalog["circuits"]:
      valid = tuple(
        (int(row["x"]), int(row["y"])) for row in circuit["upper_rows"]
      )
      lower_base_rows = tuple(map(int, circuit["lower_lifted_rows"]))
      for item in circuit["forbidden_constraints"]:
        upper_mask = int(item["upper_mask"])
        lower_mask = int(item["matching_lower_mask"])
        choices = tuple(
          (semantic_index(left, right), (upper_mask >> index) & 1)
          for index, (left, right) in enumerate(valid)
        )
        lower_rows = tuple(
          (row << 1) | ((lower_mask >> index) & 1)
          for index, row in enumerate(lower_base_rows)
        )
        initial_conflicts.append(OneBitRefinementConflict(
          choices, lower_rows
        ))

  for source in args.refinement_conflict_source:
    prior = json.loads(source.read_text(encoding="utf-8"))
    if int(prior["modulus"]) != modulus:
      raise ValueError(f"refinement result {source} has the wrong modulus")
    for item in prior.get("refinement_conflict_details", ()):
      initial_conflicts.append(OneBitRefinementConflict(
        tuple((int(row), int(bit)) for row, bit in item["choices"]),
        tuple(map(int, item["lower_rows"])),
      ))

  # Equal choice patterns are the same SAT nogood even when independently
  # witnessed by different lower rows. Keep one exact witness for resumption.
  initial_conflicts = list({
    conflict.choices: conflict for conflict in initial_conflicts
  }.values())
  if args.fix_catalog_state_source is not None:
    fixed_source = json.loads(
      args.fix_catalog_state_source.read_text(encoding="utf-8")
    )
    if int(fixed_source["modulus"]) != modulus:
      raise ValueError("fixed catalog state has the wrong modulus")
    fixed_refinement_values = [
      (int(item["semantic_row"]), int(item["state"]))
      for item in fixed_source["satisfying_state"]
      if bool(item["catalog_constrained"])
    ]

  def progress(event: str, payload) -> None:
    print(json.dumps({"event": event, **payload}), flush=True)

  result = synthesize_one_bit_refinement_qubo(
    predicate,
    input_count,
    tuple(quotient_columns),
    fixed_refinement_values=tuple(fixed_refinement_values),
    trade_hyperedges=trades,
    initial_conflicts=tuple(initial_conflicts),
    time_limit=float(args.time_limit),
    maximum_iterations=int(args.maximum_iterations),
    cut_batch_size=int(args.cut_batch_size),
    minimize_conflicts=True,
    sparse_ray_trials=int(args.sparse_ray_trials),
    sparse_ray_seed=int(args.sparse_ray_seed),
    expand_unit_circuits=bool(args.expand_unit_circuits),
    progress=progress,
    care_mask=care,
    threads=int(args.threads),
  )
  exact = result.encoding
  color_witnesses = []
  if result.refinement_column:
    for row_index, expected in enumerate(predicate):
      if expected:
        left, right = values(rows[row_index])
        color_witnesses.append((
          left, right, int(result.refinement_column[row_index])
        ))
  payload = {
    "format": "cryptoqubo.modular-quotient-leaf.v1",
    "modulus": modulus,
    "target": target,
    "state_bits": 1,
    "residue_weights": tuple(1 << bit for bit in range(width)),
    "quotient_weights": quotient_weights,
    "exponent_weights": (),
    "exponent_positions": (),
    "exponent_linear_masks": None,
    "witness": "four_color",
    "primitive_root": None,
    "exponent_code": None,
    "exponent_offset": 0,
    "scale": None,
    "color_witnesses": color_witnesses,
    "correction_products": (),
    "canonical_binary": True,
    "out_of_range_is_dont_care": True,
    "canonical_quotient": False,
    "input_variables": input_count,
    "auxiliary_variables": len(quotient_weights) + 1,
    "refinement_status": result.status,
    "refinement_conflicts": len(result.conflicts),
    "refinement_checks": result.coefficient_checks,
    "initial_sparse_conflicts": len(initial_conflicts),
    "refinement_conflict_details": tuple(
      {
        "choices": conflict.choices,
        "lower_rows": conflict.lower_rows,
      }
      for conflict in result.conflicts
    ),
    "result": None if exact is None else {
      key: value for key, value in asdict(exact).items()
      if key != "auxiliary_truth_columns"
    },
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(json.dumps({
    "modulus": modulus,
    "status": result.status,
    "sat_iterations": result.sat_iterations,
    "coefficient_checks": result.coefficient_checks,
    "conflicts": len(result.conflicts),
    "lower_rows": result.lower_rows,
    "elapsed": result.elapsed,
  }), flush=True)


if __name__ == "__main__":
  main()

#!/usr/bin/env python3
"""Jointly select checksum representatives and separate a finite cut bank.

This is the master problem for margin-aware codebook CEGAR.  It is not a full
QUBO certificate until a global valid/invalid oracle finds no further cuts.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import time

import gurobipy as gp
from gurobipy import GRB

from analyze_quadratic_zero_rank import checksum_quotient_rows
from search_rank_aware_checksum_codebooks import (
  combined_candidates,
  grouped_operand_words,
)
from search_affine_checksum_codebook import modular_product_semantics


def feature_tuple(row):
  row = tuple(map(int, row))
  return (
    row
    + tuple(
      row[left] * row[right]
      for left in range(len(row))
      for right in range(left + 1, len(row))
    )
    + (1,)
  )


def augment_candidate(payload, row, quotient_width: int):
  coefficients = tuple(map(int, payload["checksum"]["coefficients"]))
  constant = int(payload["checksum"].get("constant", 0))
  q = int(payload["checksum"]["prime"])
  total = sum(coefficient * bit for coefficient, bit in zip(coefficients, row))
  quotient, remainder = divmod(total - constant, q)
  if remainder or not 0 <= quotient < (1 << quotient_width):
    return None
  return tuple(row) + tuple(
    (quotient >> bit) & 1 for bit in range(quotient_width)
  )


def energy_expression(coefficients, feature):
  return gp.quicksum(
    coefficients[index] for index, value in enumerate(feature) if value
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("certificate", type=Path)
  parser.add_argument("--probe", type=Path, action="append", required=True)
  parser.add_argument(
    "--include-dual-support",
    action="store_true",
    help=(
      "also add every invalid-margin row in each probe's dual obstruction; "
      "this is needed when infeasibility is collective rather than a "
      "one-row quadratic-span collision"
    ),
  )
  parser.add_argument("--coefficient-bound", type=float, default=100.0)
  parser.add_argument("--time-limit", type=float, default=14400.0)
  parser.add_argument("--threads", type=int, default=0)
  parser.add_argument("--seed", type=int, default=52119)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  payload = json.loads(args.certificate.read_text(encoding="utf-8"))
  original_rows = [
    tuple(map(int, witness["original"])) for witness in payload["zero_witnesses"]
  ]
  _augmented, metadata = checksum_quotient_rows(payload, original_rows)
  quotient_width = int(metadata["checksum_quotient_width"])
  total_variables = int(payload["original_bits"]) + quotient_width
  feature_count = 1 + total_variables * (total_variables + 1) // 2

  checksum = payload["checksum"]
  checksum_coefficients = tuple(map(int, checksum["coefficients"]))
  left_width = len(payload["left_basis"])
  q = int(checksum["prime"])
  left_groups = grouped_operand_words(
    payload["left_basis"], checksum_coefficients[:left_width],
    int(payload["modulus"]), q,
  )
  right_groups = grouped_operand_words(
    payload["right_basis"], checksum_coefficients[left_width:],
    int(payload["modulus"]), q,
  )

  semantics = modular_product_semantics(
    int(payload["modulus"]), int(payload["target"])
  )
  candidates = []
  for semantic in semantics:
    choices = {}
    for original in combined_candidates(
        payload, left_groups, right_groups, semantic
    ):
      augmented = augment_candidate(payload, original, quotient_width)
      if augmented is not None:
        choices[augmented] = tuple(original)
    if not choices:
      raise RuntimeError(f"no encodable candidate for semantic {semantic}")
    candidates.append(tuple(choices.items()))

  margin_rows = []
  margin_row_sources = []
  for path in args.probe:
    probe = json.loads(path.read_text(encoding="utf-8"))
    first = probe.get("first_sampled_collision_row")
    rows = []
    if first is not None:
      rows.append(("invalid_margin", tuple(map(int, first))))
    if args.include_dual_support:
      rows.extend(
        (item["kind"], tuple(map(int, item["row"])))
        for item in probe.get("dual_obstruction_support", ())
        if item.get("kind") in ("invalid_margin", "valid_nonnegative")
      )
    for kind, row in rows:
      if len(row) != total_variables:
        raise ValueError(f"collision width mismatch in {path}")
      item = (kind, row)
      if item not in margin_rows:
        margin_rows.append(item)
        margin_row_sources.append(str(path))
  if not margin_rows:
    raise ValueError(
      "the probes supplied no collision rows; use --include-dual-support "
      "for collective residual obstructions"
    )

  started = time.time()
  model = gp.Model("checksum_margin_master")
  model.Params.TimeLimit = args.time_limit
  model.Params.Threads = args.threads
  model.Params.Seed = args.seed
  model.Params.MIPFocus = 1
  model.Params.Presolve = 2
  model.Params.NumericFocus = 3
  model.Params.FeasibilityTol = 1e-9
  model.Params.IntFeasTol = 1e-9
  coefficients = model.addVars(
    feature_count,
    lb=-args.coefficient_bound,
    ub=args.coefficient_bound,
    vtype=GRB.CONTINUOUS,
    name="coefficient",
  )
  selectors = []
  for fiber, choices in enumerate(candidates):
    fiber_selectors = model.addVars(
      len(choices), vtype=GRB.BINARY, name=f"choose_{fiber}"
    )
    model.addConstr(fiber_selectors.sum() == 1, name=f"one_{fiber}")
    for choice, (augmented, _original) in enumerate(choices):
      energy = energy_expression(coefficients, feature_tuple(augmented))
      model.addGenConstrIndicator(
        fiber_selectors[choice], True, energy, GRB.EQUAL, 0.0,
        name=f"zero_{fiber}_{choice}",
      )
    selectors.append(fiber_selectors)
  for cut, (kind, row) in enumerate(margin_rows):
    threshold = 1.0 if kind == "invalid_margin" else 0.0
    model.addConstr(
      energy_expression(coefficients, feature_tuple(row)) >= threshold,
      name=f"{kind}_{cut}",
    )
  model.setObjective(0.0, GRB.MINIMIZE)
  model.optimize()

  has_solution = model.SolCount > 0
  selected_witnesses = []
  selected_augmented_rows = []
  coefficient_values = None
  if has_solution:
    coefficient_values = [coefficients[index].X for index in range(feature_count)]
    for semantic, choices, fiber_selectors in zip(semantics, candidates, selectors):
      choice = max(range(len(choices)), key=lambda index: fiber_selectors[index].X)
      _augmented, original = choices[choice]
      selected_augmented_rows.append(_augmented)
      selected_witnesses.append({
        "semantic": list(semantic),
        "original": list(original),
        "auxiliary": [],
      })

  selected_energies = []
  collision_energies = []
  postsolve_valid = False
  if has_solution:
    selected_energies = [
      sum(value * coefficient for value, coefficient in zip(
        feature_tuple(row), coefficient_values
      ))
      for row in selected_augmented_rows
    ]
    collision_energies = [
      sum(value * coefficient for value, coefficient in zip(
        feature_tuple(row), coefficient_values
      ))
      for _kind, row in margin_rows
    ]
    postsolve_valid = (
      max(map(abs, selected_energies), default=0.0) <= 1e-6
      and all(
        energy >= (1.0 if kind == "invalid_margin" else 0.0) - 1e-6
        for energy, (kind, _row) in zip(collision_energies, margin_rows)
      )
    )

  result = dict(payload)
  result.update({
    "format": "cryptoqubo.checksum-margin-master.v1",
    "source": str(args.certificate),
    "status": (
      "sat" if postsolve_valid else
      "numerical_invalid" if has_solution else
      "infeasible" if model.Status == GRB.INFEASIBLE else
      "no_incumbent"
    ),
    "gurobi_status": int(model.Status),
    "runtime_seconds": time.time() - started,
    "modulus": payload["modulus"],
    "target": payload["target"],
    "total_variables": total_variables,
    "quadratic_feature_count": feature_count,
    "semantic_fibers": len(semantics),
    "representative_candidates": sum(map(len, candidates)),
    "minimum_candidates_per_fiber": min(map(len, candidates)),
    "maximum_candidates_per_fiber": max(map(len, candidates)),
    "collision_probes": [str(path) for path in args.probe],
    "collision_rows": len(margin_rows),
    "invalid_margin_rows": sum(
      kind == "invalid_margin" for kind, _row in margin_rows
    ),
    "valid_nonnegative_rows": sum(
      kind == "valid_nonnegative" for kind, _row in margin_rows
    ),
    "collision_row_sources": margin_row_sources,
    "included_dual_support": bool(args.include_dual_support),
    "coefficient_bound": args.coefficient_bound,
    "coefficients": coefficient_values,
    "zero_witnesses": selected_witnesses,
    "postsolve_valid": postsolve_valid,
    "maximum_selected_absolute_energy": (
      max(map(abs, selected_energies), default=None)
    ),
    "collision_energies": collision_energies,
    "proof_scope": (
      "Finite collision-bank master only. SAT proves coordinated representative "
      "selection can separate the listed invalid rows; it does not prove global "
      "valid-row nonnegativity or global invalid-row margin."
    ),
  })
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({
    key: value for key, value in result.items()
    if key not in ("coefficients", "zero_witnesses")
  }, indent=2))


if __name__ == "__main__":
  main()

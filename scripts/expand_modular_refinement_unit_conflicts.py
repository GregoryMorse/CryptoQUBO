#!/usr/bin/env python3
"""Recover complete nonlinear predicates from saved unit Farkas conflicts."""

from __future__ import annotations

import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import qubo_features
from compiler.global_exposure_qubo import _lifted_bits
from scripts.scan_inverse_three_cycle_circuits import _canonical_predicate


def _state_constraint(upper_bits, lower_bits):
  def moment(rows, mask):
    return (mask.bit_count(),) + tuple(
      sum(row[column] for index, row in enumerate(rows) if (mask >> index) & 1)
      for column in range(len(rows[0]))
    )

  lower_moments = {}
  for mask in range(1 << len(lower_bits)):
    lower_moments.setdefault(moment(lower_bits, mask), mask)
  return tuple(
    (mask, lower_moments[value])
    for mask in range(1 << len(upper_bits))
    for value in (moment(upper_bits, mask),)
    if value in lower_moments
  )


def _minimum_anf(
  row_bits: tuple[tuple[int, ...], ...], values: tuple[int, ...]
) -> tuple[int, tuple[tuple[int, ...], ...]]:
  """Find a minimum-degree ANF extension on the specified partial domain."""
  import itertools

  variable_count = len(row_bits[0])
  for degree in range(variable_count + 1):
    terms = tuple(
      term for size in range(degree + 1)
      for term in itertools.combinations(range(variable_count), size)
    )
    pivots = {}
    consistent = True
    for row, value in zip(row_bits, values):
      coefficients = sum(
        1 << index for index, term in enumerate(terms)
        if all(row[variable] for variable in term)
      )
      rhs = int(value)
      while coefficients:
        pivot = (coefficients & -coefficients).bit_length() - 1
        if pivot not in pivots:
          pivots[pivot] = (coefficients, rhs)
          break
        other, other_rhs = pivots[pivot]
        coefficients ^= other
        rhs ^= other_rhs
      if not coefficients and rhs:
        consistent = False
        break
    if not consistent:
      continue
    solution = 0
    for pivot in sorted(pivots, reverse=True):
      coefficients, rhs = pivots[pivot]
      remainder = coefficients & ~(1 << pivot)
      bit = rhs ^ ((remainder & solution).bit_count() & 1)
      if bit:
        solution |= 1 << pivot
    return degree, tuple(
      term for index, term in enumerate(terms) if (solution >> index) & 1
    )
  raise AssertionError("every partial Boolean function has an ANF extension")


def expand(payload: dict) -> dict:
  modulus = int(payload["modulus"])
  width = len(payload["residue_weights"])
  quotient_weights = tuple(map(int, payload["quotient_weights"]))
  quotient_width = len(quotient_weights)
  input_count = 2 * width
  auxiliary_count = quotient_width + 1
  variable_count = input_count + auxiliary_count
  lifted = _lifted_bits(variable_count)
  semantic_bits = _lifted_bits(input_count)
  powers = tuple(1 << bit for bit in range(width))

  def values(semantic: int) -> tuple[int, int]:
    row = semantic_bits[semantic]
    return (
      sum(int(bit) * weight for bit, weight in zip(row[:width], powers)),
      sum(int(bit) * weight for bit, weight in zip(row[width:], powers)),
    )

  def quotient_index(left: int, right: int) -> int:
    quotient = (left * right - int(payload["target"])) // modulus
    prefix = sum(quotient_weights[:-1])
    final = int(quotient > prefix)
    remainder = quotient - final * quotient_weights[-1]
    bits = tuple((remainder >> bit) & 1
                 for bit in range(quotient_width - 1)) + (final,)
    result = 0
    for bit in bits:
      result = (result << 1) | bit
    return result

  circuits = []
  seen = set()
  for conflict_index, conflict in enumerate(
      payload.get("refinement_conflict_details", ())
  ):
    choices = tuple((int(row), int(bit)) for row, bit in conflict["choices"])
    lower_rows = tuple(map(int, conflict["lower_rows"]))
    if not choices or len(choices) != len(lower_rows) or len(choices) > 12:
      continue
    upper_rows = []
    decoded_upper = []
    for semantic, state in choices:
      left, right = values(semantic)
      q_index = quotient_index(left, right)
      upper_rows.append(
        (semantic << auxiliary_count) | (q_index << 1) | state
      )
      decoded_upper.append({"semantic_row": semantic, "x": left, "y": right})
    upper_rows = tuple(upper_rows)
    upper_features = tuple(
      qubo_features(tuple(map(int, lifted[row]))) for row in upper_rows
    )
    lower_features = tuple(
      qubo_features(tuple(map(int, lifted[row]))) for row in lower_rows
    )
    upper_moments = tuple(map(sum, zip(*upper_features)))
    lower_moments = tuple(map(sum, zip(*lower_features)))
    if upper_moments != lower_moments:
      continue
    upper_base = tuple(
      tuple(map(int, lifted[row][:-1])) for row in upper_rows
    )
    lower_base = tuple(
      tuple(map(int, lifted[row][:-1])) for row in lower_rows
    )
    constraints = _state_constraint(upper_base, lower_base)
    lower_base_rows = tuple(row >> 1 for row in lower_rows)
    key = (
      tuple(sorted(semantic for semantic, _state in choices)),
      tuple(sorted(lower_base_rows)),
    )
    if key in seen:
      continue
    seen.add(key)
    forbidden = tuple(mask for mask, _lower in constraints)
    canonical = (
      _canonical_predicate(forbidden, len(choices))
      if len(choices) <= 8 else ()
    )
    circuits.append({
      "source_conflict": conflict_index,
      "support_rows": 2 * len(choices),
      "upper_rows": decoded_upper,
      "lower_lifted_rows": lower_base_rows,
      "forbidden_count": len(constraints),
      "forbidden_constraints": tuple(
        {"upper_mask": upper, "matching_lower_mask": lower}
        for upper, lower in constraints
      ),
      "predicate_canonical": canonical,
      "predicate_sha256": sha256(bytes(canonical)).hexdigest() if canonical else None,
      "zero_moments_verified": True,
    })
  from pysat.solvers import Solver

  semantic_rows = tuple(sorted({
    int(row["semantic_row"])
    for circuit in circuits for row in circuit["upper_rows"]
  }))
  label_variable = {
    row: index + 1 for index, row in enumerate(semantic_rows)
  }
  solver = Solver(name="cadical195")
  selectors = []
  try:
    if semantic_rows:
      solver.add_clause([-label_variable[semantic_rows[0]]])
    next_variable = len(label_variable) + 1
    for circuit in circuits:
      selector = next_variable
      next_variable += 1
      selectors.append(selector)
      upper = tuple(
        int(row["semantic_row"]) for row in circuit["upper_rows"]
      )
      for constraint in circuit["forbidden_constraints"]:
        mask = int(constraint["upper_mask"])
        solver.add_clause([
          -selector,
          *(
            -label_variable[row] if (mask >> index) & 1
            else label_variable[row]
            for index, row in enumerate(upper)
          ),
        ])
    intersection_status = "sat"
    core_indices = ()
    satisfying_state = ()
    minimum_anf_degree = None
    minimum_anf_terms = ()
    if not solver.solve(assumptions=selectors):
      intersection_status = "unsat"
      raw_core = set(solver.get_core() or selectors)
      core = [selector for selector in selectors if selector in raw_core]
      changed = True
      while changed:
        changed = False
        for dropped in tuple(core):
          candidate = [selector for selector in core if selector != dropped]
          if not solver.solve(assumptions=candidate):
            core = candidate
            changed = True
            break
      core_indices = tuple(selectors.index(selector) for selector in core)
    else:
      positive = {literal for literal in solver.get_model() if literal > 0}
      valid_semantic_rows = tuple(
        semantic for semantic in range(1 << input_count)
        for left, right in (values(semantic),)
        if left < modulus and right < modulus
        and left * right % modulus == int(payload["target"]) % modulus
      )
      state_values = tuple(
        int(row in label_variable and label_variable[row] in positive)
        for row in valid_semantic_rows
      )
      satisfying_state = tuple(
        {
          "semantic_row": semantic,
          "x": values(semantic)[0],
          "y": values(semantic)[1],
          "state": state,
          "catalog_constrained": semantic in label_variable,
        }
        for semantic, state in zip(valid_semantic_rows, state_values)
      )
      minimum_anf_degree, minimum_anf_terms = _minimum_anf(
        tuple(tuple(map(int, semantic_bits[row])) for row in valid_semantic_rows),
        state_values,
      )
  finally:
    solver.delete()
  return {
    "format": "cryptoqubo.modular-circuit-intersection.v1",
    "modulus": modulus,
    "target": int(payload["target"]),
    "quotient_weights": quotient_weights,
    "source": payload.get("format"),
    "circuits": circuits,
    "distinct_circuits": len(circuits),
    "intersection_status": intersection_status,
    "unsat_core_circuit_indices": core_indices,
    "satisfying_state": satisfying_state,
    "minimum_anf_degree_on_valid_rows": minimum_anf_degree,
    "minimum_anf_terms": minimum_anf_terms,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("source", type=Path)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  result = expand(json.loads(args.source.read_text(encoding="utf-8")))
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(json.dumps({
    "modulus": result["modulus"],
    "unit_circuits": result["distinct_circuits"],
    "intersection_status": result["intersection_status"],
    "unsat_core": result["unsat_core_circuit_indices"],
    "minimum_anf_degree": result["minimum_anf_degree_on_valid_rows"],
  }))


if __name__ == "__main__":
  main()

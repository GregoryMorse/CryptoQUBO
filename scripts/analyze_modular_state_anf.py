#!/usr/bin/env python3
"""Find the exact minimum-degree, minimum-term ANF of a modular state bit."""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.expand_modular_refinement_unit_conflicts import _minimum_anf


def state_witness_fingerprint(payload: dict) -> str:
  """Identify the partial state function independently of row ordering."""

  rows = sorted(
    (int(left), int(right), int(state))
    for left, right, state in payload.get("color_witnesses", ())
  )
  canonical = json.dumps(
    {
      "modulus": int(payload["modulus"]),
      "target": int(payload["target"]),
      "state_bits": int(payload.get("state_bits", 0)),
      "rows": rows,
    },
    separators=(",", ":"),
  ).encode("ascii")
  return hashlib.sha256(canonical).hexdigest()


def _xor_clauses(first: int, second: int, result: int):
  """CNF for ``result == first XOR second``."""

  return (
    (first, second, -result),
    (-first, -second, -result),
    (first, -second, result),
    (-first, second, result),
  )


def minimum_term_anf(
    rows: tuple[tuple[int, ...], ...], values: tuple[int, ...], degree: int,
) -> tuple[tuple[int, ...], ...]:
  """Minimize ANF support exactly at a fixed maximum degree."""

  from pysat.card import CardEnc, EncType
  from pysat.solvers import Solver

  variable_count = len(rows[0])
  terms = tuple(
    term for size in range(degree + 1)
    for term in itertools.combinations(range(variable_count), size)
  )
  base_clauses = []
  top = len(terms)
  for row, value in zip(rows, values):
    active = [
      index + 1 for index, term in enumerate(terms)
      if all(row[variable] for variable in term)
    ]
    if not active:
      if value:
        base_clauses.append(())
      continue
    parity = active[0]
    for literal in active[1:]:
      top += 1
      base_clauses.extend(_xor_clauses(parity, literal, top))
      parity = top
    base_clauses.append((parity if value else -parity,))

  def solve(bound: int):
    solver = Solver(name="cadical195")
    for clause in base_clauses:
      solver.add_clause(clause)
    if bound < len(terms):
      cardinality = CardEnc.atmost(
        lits=tuple(range(1, len(terms) + 1)), bound=bound,
        top_id=top, encoding=EncType.totalizer,
      )
      for clause in cardinality.clauses:
        solver.add_clause(clause)
    solver.set_phases(tuple(-index for index in range(1, len(terms) + 1)))
    satisfiable = solver.solve()
    model = solver.get_model() if satisfiable else None
    solver.delete()
    return model

  _degree, first_solution = _minimum_anf(rows, values)
  upper = len(first_solution)
  lower = 0
  best_model = solve(upper)
  if best_model is None:
    raise AssertionError("the fixed degree was reported feasible")
  while lower < upper:
    middle = (lower + upper) // 2
    model = solve(middle)
    if model is None:
      lower = middle + 1
    else:
      upper = middle
      best_model = model
  if best_model is None or upper != len(first_solution):
    best_model = solve(upper)
  positive = {literal for literal in best_model if literal > 0}
  selected = tuple(
    term for index, term in enumerate(terms, 1) if index in positive
  )
  if len(selected) != upper:
    raise AssertionError("cardinality optimum and recovered support disagree")
  for row, expected in zip(rows, values):
    actual = sum(
      all(row[variable] for variable in term) for term in selected
    ) & 1
    if actual != expected:
      raise AssertionError("recovered ANF does not match the partial function")
  return selected


def analyze(payload: dict) -> dict:
  if payload.get("result", {}).get("status") != "sat":
    raise ValueError("the source must contain an exact SAT certificate")
  if int(payload.get("state_bits", 0)) != 1:
    raise ValueError("the source must contain exactly one state bit")
  modulus = int(payload["modulus"])
  width = (modulus - 1).bit_length()
  names = tuple(f"x{bit}" for bit in range(width)) + tuple(
    f"y{bit}" for bit in range(width)
  )
  witnesses = tuple(tuple(map(int, row)) for row in payload["color_witnesses"])
  rows = tuple(
    tuple((left >> bit) & 1 for bit in range(width))
    + tuple((right >> bit) & 1 for bit in range(width))
    for left, right, _state in witnesses
  )
  raw_values = tuple(state for _left, _right, state in witnesses)
  candidates = []
  for complemented, values in (
      (False, raw_values), (True, tuple(1 ^ value for value in raw_values))
  ):
    degree, _seed = _minimum_anf(rows, values)
    support = minimum_term_anf(rows, values, degree)
    candidates.append((degree, len(support), complemented, support))
  degree, term_count, complemented, support = min(candidates)

  def render(term):
    return "1" if not term else "*".join(names[index] for index in term)

  return {
    "format": "cryptoqubo.modular-state-anf.v1",
    "modulus": modulus,
    "target": int(payload["target"]),
    "source": payload.get("format"),
    "state_witness_sha256": state_witness_fingerprint(payload),
    "valid_rows": len(rows),
    "input_variables": names,
    "state_complemented": complemented,
    "minimum_degree": degree,
    "minimum_terms_at_degree": term_count,
    "terms": tuple(tuple(names[index] for index in term) for term in support),
    "expression": " ^ ".join(render(term) for term in support) or "0",
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("source", type=Path)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  result = analyze(json.loads(args.source.read_text(encoding="utf-8")))
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()

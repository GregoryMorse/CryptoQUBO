#!/usr/bin/env python3
"""Search simple quadratic state witnesses for modular quotient leaves.

The exposed coordinates are the canonical operand bits ``x``, ``y`` and the
bounded arithmetic quotient bits ``q``.  Each candidate state is one product
of two distinct exposed coordinates.  Residual octahedral trades reject
useless candidates before exact fixed-witness QUBO synthesis.  Per-candidate
files make server campaigns sharded and restartable.
"""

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

from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo
from scripts.search_modular_quotient_state_functions import (
  make_problem,
  pair_for_row,
)


def visible_columns(problem) -> tuple[tuple[str, tuple[int, ...]], ...]:
  input_count = 2 * problem.width
  rows = range(1 << input_count)
  input_columns = tuple(
    tuple((row >> (input_count - 1 - index)) & 1 for row in rows)
    for index in range(input_count)
  )
  # The predicate builders interpret each tuple block in little-endian order;
  # the integer row index itself is big-endian only as an enumeration detail.
  named_inputs = tuple(
    (f"x{index}", input_columns[index])
    for index in range(problem.width)
  ) + tuple(
    (f"y{index}", input_columns[problem.width + index])
    for index in range(problem.width)
  )
  named_quotients = tuple(
    (f"q{index}", column)
    for index, column in enumerate(problem.quotient_columns)
  )
  return named_inputs + named_quotients


def monomial_terms(problem, *, operand_only: bool = False) -> tuple[
  tuple[str, tuple[int, ...]], ...
]:
  """Return distinct visible quadratic monomials on the true rows."""

  visible = visible_columns(problem)
  seen = set()
  terms = []
  for (first_name, first), (second_name, second) in itertools.combinations(
      visible, 2
  ):
    if operand_only and (first_name.startswith("q") or second_name.startswith("q")):
      continue
    column = tuple(left * right for left, right in zip(first, second))
    signature = tuple(column[row] for row in problem.true_rows)
    if signature in seen:
      continue
    seen.add(signature)
    terms.append((f"{first_name}*{second_name}", column))
  return tuple(terms)


def quadratic_state_candidates(
  problem, terms: int = 1, *, common_factor: bool = False,
  operand_only: bool = False,
) -> tuple[
  tuple[str, tuple[int, ...]], ...
]:
  """Return distinct, trade-compatible XORs of quadratic monomials."""

  if terms not in (1, 2):
    raise ValueError("the implemented quadratic ANF width is one or two")
  atoms = monomial_terms(problem, operand_only=operand_only)
  seen = set()
  candidates = []
  for selected in itertools.combinations(atoms, terms):
    if common_factor and not set.intersection(*(
        set(name.split("*")) for name, _column in selected
    )):
      continue
    expression = "^".join(name for name, _column in selected)
    column = tuple(
      sum(atom[row] for _name, atom in selected) % 2
      for row in range(len(problem.predicate))
    )
    signature = tuple(column[row] for row in problem.true_rows)
    if signature in seen:
      continue
    if any(
      sum(column[row] for row in edge) % 2 != 1
      for edge in problem.residual_trades
    ):
      continue
    seen.add(signature)
    candidates.append((expression, column))
  return tuple(candidates)


def monomial_candidates(problem) -> tuple[
  tuple[str, tuple[int, ...]], ...
]:
  """Backward-compatible name for one-term quadratic state candidates."""

  return quadratic_state_candidates(problem, 1)


def _write_json(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--output-dir", type=Path)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--time-limit", type=float, default=300.0)
  parser.add_argument("--maximum-iterations", type=int, default=10000)
  parser.add_argument("--cut-batch-size", type=int, default=16384)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument(
    "--terms", type=int, choices=(1, 2), default=1,
    help="number of monomials XORed into the state bit (default: 1)",
  )
  parser.add_argument(
    "--common-factor", action="store_true",
    help="for two terms, require a factored form u*(v XOR w)",
  )
  parser.add_argument(
    "--operand-only", action="store_true",
    help="exclude quotient bits from every state monomial",
  )
  parser.add_argument("--stop-on-sat", action="store_true")
  parser.add_argument("--dry-run", action="store_true")
  parser.add_argument(
    "--list-expressions", action="store_true",
    help="include every candidate expression in the initial JSON event",
  )
  parser.add_argument(
    "--state-constraint-source", type=Path, action="append", default=[],
    help="reject candidates forbidden by an exact sparse-circuit constraint",
  )
  parser.add_argument(
    "--include-constraint-swaps", action="store_true",
    help="also enforce each sparse circuit after swapping x and y",
  )
  args = parser.parse_args()
  if args.shard_count < 1 or not 0 <= args.shard_index < args.shard_count:
    parser.error("shard index must lie in [0, shard count)")

  problem = make_problem(args.modulus, args.target)
  candidates = quadratic_state_candidates(
    problem, int(args.terms), common_factor=bool(args.common_factor),
    operand_only=bool(args.operand_only),
  )
  before_circuit_filter = len(candidates)
  installed_constraints = 0
  pair_rows = {
    pair: row for row, pair in zip(problem.true_rows, problem.true_pairs)
  }
  for source in args.state_constraint_source:
    constraint = json.loads(source.read_text(encoding="utf-8"))
    if int(constraint["modulus"]) != problem.modulus:
      raise ValueError(f"constraint {source} has the wrong modulus")
    forbidden = frozenset(map(int, constraint["forbidden_colorings"]))
    orientations = (False, True) if args.include_constraint_swaps else (False,)
    for swapped in orientations:
      circuit_rows = tuple(
        pair_rows[(int(right), int(left)) if swapped else (int(left), int(right))]
        for left, right, _quotient in constraint["valid_pairs"]
      )
      candidates = tuple(
        (expression, column) for expression, column in candidates
        if sum(
          int(column[row]) << index
          for index, row in enumerate(circuit_rows)
        ) not in forbidden
      )
      installed_constraints += 1
  selected = tuple(
    candidate for index, candidate in enumerate(candidates)
    if index % args.shard_count == args.shard_index
  )
  summary = {
    "event": "monomial_space",
    "modulus": problem.modulus,
    "target": problem.target,
    "residual_trades": len(problem.residual_trades),
    "trade_compatible_distinct_monomials": before_circuit_filter,
    "circuit_compatible_distinct_monomials": len(candidates),
    "before_circuit_filter": before_circuit_filter,
    "circuit_constraints": installed_constraints,
    "terms": int(args.terms),
    "common_factor": bool(args.common_factor),
    "operand_only": bool(args.operand_only),
    "shard": [args.shard_index, args.shard_count],
    "selected": len(selected),
  }
  if args.list_expressions:
    summary["expressions"] = [name for name, _column in candidates]
  print(json.dumps(summary), flush=True)
  if args.dry_run:
    return

  output_dir = args.output_dir or (
    ROOT / "research_results" / "linear_leaf" / "monomial"
    / f"p{problem.modulus}"
  )
  for position, (expression, raw_column) in enumerate(selected, 1):
    safe_name = expression.replace("*", "_").replace("^", "__xor__")
    path = output_dir / f"{safe_name}.json"
    if path.exists():
      try:
        prior = json.loads(path.read_text(encoding="utf-8"))
      except (OSError, json.JSONDecodeError):
        prior = {}
      status = (prior.get("result") or {}).get("status")
      if status in ("sat", "infeasible"):
        if status == "sat" and args.stop_on_sat:
          break
        continue

    true_rows = frozenset(problem.true_rows)
    column = tuple(
      raw_column[row] if row in true_rows else 0
      for row in range(len(problem.predicate))
    )
    result = synthesize_fixed_witness_qubo(
      problem.predicate,
      2 * problem.width,
      problem.quotient_columns + (column,),
      care_mask=problem.care,
      time_limit=float(args.time_limit),
      maximum_iterations=int(args.maximum_iterations),
      cut_batch_size=int(args.cut_batch_size),
      threads=int(args.threads),
    )
    color_witnesses = [
      (left, right, int(column[row]))
      for row, (left, right) in zip(problem.true_rows, problem.true_pairs)
    ]
    payload = {
      "format": "cryptoqubo.modular-quotient-leaf.v1",
      "modulus": problem.modulus,
      "target": problem.target,
      "state_bits": 1,
      "state_expression": expression,
      "residue_weights": tuple(1 << bit for bit in range(problem.width)),
      "quotient_weights": problem.quotient_weights,
      "exponent_weights": (),
      "exponent_positions": (),
      "exponent_linear_masks": None,
      "witness": (
        "visible_monomial" if int(args.terms) == 1 else "visible_quadratic"
      ),
      "primitive_root": None,
      "exponent_code": None,
      "exponent_offset": 0,
      "scale": None,
      "color_witnesses": color_witnesses,
      "correction_products": (),
      "canonical_binary": True,
      "out_of_range_is_dont_care": True,
      "canonical_quotient": False,
      "input_variables": 2 * problem.width,
      "auxiliary_variables": len(problem.quotient_weights) + 1,
      "result": {
        key: value for key, value in asdict(result).items()
        if key != "auxiliary_truth_columns"
      },
    }
    _write_json(path, payload)
    print(json.dumps({
      "event": "candidate",
      "position": position,
      "selected": len(selected),
      "expression": expression,
      "status": result.status,
      "seconds": result.elapsed,
      "path": str(path),
    }), flush=True)
    if result.status == "sat" and args.stop_on_sat:
      break


if __name__ == "__main__":
  main()

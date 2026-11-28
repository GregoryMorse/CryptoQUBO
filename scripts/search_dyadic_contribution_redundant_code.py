#!/usr/bin/env python3
"""Exact fixed-weight search for a five-port redundant contribution code.

The six effective source bits determine one of 16 weighted contributions.
Five state bits decode that contribution modulo 16.  All state words with the
right contribution are semantically valid, but only one per source word must
attain zero energy.  The joint MILP selects those representatives and the
quadratic separator together.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import evaluate_qubo  # noqa: E402
from scripts.search_dyadic_contribution_codebook import _target  # noqa: E402
from scripts.search_dyadic_contribution_stripped import _lift  # noqa: E402


def _features(bits: tuple[int, ...]) -> tuple[int, ...]:
  return (
    1,
    *bits,
    *(bits[i] * bits[j]
      for i in range(len(bits)) for j in range(i + 1, len(bits))),
  )


def _bits(value: int, width: int) -> tuple[int, ...]:
  return tuple((value >> shift) & 1 for shift in range(width - 1, -1, -1))


def _parse_weights(text: str) -> tuple[int, ...]:
  result = tuple(int(part) % 16 for part in text.split(","))
  if len(result) != 5:
    raise argparse.ArgumentTypeError("exactly five comma-separated weights required")
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--weights", type=_parse_weights, required=True)
  parser.add_argument("--bound", type=int, default=4096)
  parser.add_argument("--timeout", type=float, default=120)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--integer", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  import gurobipy as gp
  from gurobipy import GRB

  _table, codes, _seeds, offset, inputs, _states = _target()
  if any(codes[row] != codes[row & 63] for row in range(512)):
    raise AssertionError("the claimed three source ports are not free")
  representations = {
    residue: tuple(
      state for state in range(32)
      if sum(weight * bit for weight, bit in zip(args.weights, _bits(state, 5)))
         % 16 == residue
    )
    for residue in range(16)
  }
  if any(not rows for rows in representations.values()):
    raise ValueError("weights do not cover every contribution residue")

  start = time.monotonic()
  model = gp.Model("dyadic_contribution_redundant_code")
  model.Params.OutputFlag = 1
  model.Params.TimeLimit = args.timeout
  model.Params.Threads = args.threads
  model.Params.Seed = args.seed
  model.Params.MIPGap = 0
  coefficient_count = 1 + 11 + 11 * 10 // 2
  q = model.addVars(
    coefficient_count, lb=-args.bound, ub=args.bound,
    vtype=GRB.INTEGER if args.integer else GRB.CONTINUOUS, name="q",
  )

  def energy(input_word: int, state: int):
    feature = _features((*_bits(input_word, 6), *_bits(state, 5)))
    return gp.quicksum(value * q[index]
                       for index, value in enumerate(feature) if value)

  selected = {}
  for input_word in range(64):
    expected = codes[input_word]
    valid_states = representations[expected]
    for state in range(32):
      expression = energy(input_word, state)
      if state in valid_states:
        model.addConstr(expression >= 0,
                        name=f"valid_{input_word}_{state}")
        selected[input_word, state] = model.addVar(
          vtype=GRB.BINARY, name=f"select_{input_word}_{state}"
        )
        model.addGenConstrIndicator(
          selected[input_word, state], True, expression == 0,
          name=f"zero_{input_word}_{state}",
        )
      else:
        model.addConstr(expression >= 1,
                        name=f"invalid_{input_word}_{state}")
    model.addConstr(
      gp.quicksum(selected[input_word, state] for state in valid_states) >= 1,
      name=f"covered_{input_word}",
    )
  # Do not pin a representative: with a general redundant codebook there is no
  # complement gauge that makes a particular state word safe to select.
  model.setObjective(0.0, GRB.MINIMIZE)
  model.optimize()

  status = {
    GRB.OPTIMAL: "relaxation_sat" if not args.integer else "sat",
    GRB.INFEASIBLE: "unsat_within_bound",
    GRB.TIME_LIMIT: "unknown",
    GRB.INTERRUPTED: "unknown",
  }.get(model.Status, f"gurobi_status_{model.Status}")
  reduced = full = None
  verified = False
  if model.SolCount:
    values = tuple(float(q[index].X) for index in range(coefficient_count))
    if all(abs(value - round(value)) <= 1e-8 for value in values):
      reduced = tuple(int(round(value)) for value in values)
      full = _lift(reduced)
      for visible_word in range(1 << 14):
        bits = tuple((visible_word >> (13 - index)) & 1 for index in range(14))
        input_word = sum(bits[index] << (8 - index) for index in range(9))
        contribution = sum(
          args.weights[index] * bits[9 + index] for index in range(5)
        ) % 16
        valid = contribution == codes[input_word]
        value = evaluate_qubo(full, bits)
        if value < 0 or ((value == 0) != valid and value == 0):
          raise AssertionError(
            f"lifted relation failed at {visible_word}: {value}, {valid}"
          )
      # The previous loop excludes invalid zeros.  Existential coverage is
      # checked separately because valid nonzero rows are explicitly allowed.
      for input_word in range(512):
        if not any(
          evaluate_qubo(full, (*_bits(input_word, 9), *_bits(state, 5))) == 0
          for state in representations[codes[input_word]]
        ):
          raise AssertionError(f"semantic {input_word} has no zero representative")
      verified = True
      status = "sat"

  payload = {
    "format": "cryptoqubo.dyadic-contribution-redundant-code.v1",
    "status": status,
    "verified": verified,
    "integer_coefficients_requested": args.integer,
    "weights_mod16": list(args.weights),
    "decoder_state_weights": [64 * weight for weight in args.weights],
    "representation_counts": {
      str(key): len(value) for key, value in representations.items()
    },
    "coefficient_bound": args.bound,
    "total_logical_variables": 23,
    "radix_variables": 23,
    "auxiliary_variables": 0,
    "decoder_offset": offset,
    "decoder_input_weights": [signal.weight for signal in reversed(inputs)],
    "reduced_coefficients": list(reduced) if reduced is not None else None,
    "coefficients": list(full) if full is not None else None,
    "maximum_absolute_coefficient": (
      max(map(abs, full)) if full is not None else None
    ),
    "nnz": sum(value != 0 for value in full) if full is not None else None,
    "gurobi_status": model.Status,
    "solution_count": model.SolCount,
    "node_count": model.NodeCount,
    "runtime_seconds": model.Runtime,
    "elapsed_seconds": time.monotonic() - start,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "verified", "weights_mod16", "maximum_absolute_coefficient",
    "nnz", "node_count", "runtime_seconds",
  )}))


if __name__ == "__main__":
  main()

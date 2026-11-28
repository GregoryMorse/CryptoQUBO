#!/usr/bin/env python3
"""One-shot exact joint MILP for the stripped r=10 contribution relation.

The visible relation has six effective input bits and four contribution-code
bits.  One latent Boolean state chooses which of the two lifted rows is the
zero-energy representative.  Unlike the SAT/LP decomposition, this model puts
the 64 state choices and all quadratic coefficients in one MILP using Gurobi
indicator constraints.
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


def _visible(input_word: int, code: int) -> tuple[int, ...]:
  return (
    *((input_word >> shift) & 1 for shift in range(5, -1, -1)),
    *((code >> shift) & 1 for shift in range(3, -1, -1)),
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--bound", type=int, default=4096)
  parser.add_argument("--timeout", type=float, default=900)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--continuous", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if args.bound < 1:
    raise ValueError("--bound must be positive")

  import gurobipy as gp
  from gurobipy import GRB

  _table, codes, _seeds, offset, inputs, _states = _target()
  if any(codes[row] != codes[row & 63] for row in range(512)):
    raise AssertionError("the claimed three source ports are not free")

  start = time.monotonic()
  model = gp.Model("dyadic_contribution_joint")
  model.Params.OutputFlag = 1
  model.Params.TimeLimit = args.timeout
  model.Params.Threads = args.threads
  model.Params.Seed = args.seed
  model.Params.MIPGap = 0
  variable_type = GRB.CONTINUOUS if args.continuous else GRB.INTEGER
  coefficient_count = 1 + 11 + 11 * 10 // 2
  q = model.addVars(
    coefficient_count, lb=-args.bound, ub=args.bound,
    vtype=variable_type, name="q",
  )
  witness = model.addVars(64, vtype=GRB.BINARY, name="w")
  # Complementing the latent bit is a gauge symmetry.
  model.addConstr(witness[0] == 0, name="latent_gauge")

  def energy(visible: tuple[int, ...], auxiliary: int):
    feature = _features((*visible, auxiliary))
    return gp.quicksum(value * q[index]
                       for index, value in enumerate(feature) if value)

  for input_word in range(64):
    expected = codes[input_word]
    for code in range(16):
      visible = _visible(input_word, code)
      e0 = energy(visible, 0)
      e1 = energy(visible, 1)
      if code == expected:
        model.addConstr(e0 >= 0, name=f"valid0_{input_word}")
        model.addConstr(e1 >= 0, name=f"valid1_{input_word}")
        model.addGenConstrIndicator(
          witness[input_word], False, e0 == 0,
          name=f"zero0_{input_word}",
        )
        model.addGenConstrIndicator(
          witness[input_word], True, e1 == 0,
          name=f"zero1_{input_word}",
        )
      else:
        model.addConstr(e0 >= 1, name=f"invalid0_{input_word}_{code}")
        model.addConstr(e1 >= 1, name=f"invalid1_{input_word}_{code}")

  # Feasibility first.  A zero objective avoids silently prioritizing sparsity
  # or coefficient size before the architecture is known to exist.
  model.setObjective(0.0, GRB.MINIMIZE)
  model.optimize()

  status_name = {
    GRB.OPTIMAL: "sat",
    GRB.INFEASIBLE: "unsat_within_bound",
    GRB.TIME_LIMIT: "unknown",
    GRB.INTERRUPTED: "unknown",
  }.get(model.Status, f"gurobi_status_{model.Status}")
  reduced = None
  full = None
  verified = False
  if model.SolCount:
    if args.continuous:
      candidate = tuple(float(q[index].X)
                        for index in range(coefficient_count))
      if all(abs(value - round(value)) <= 1e-8 for value in candidate):
        reduced = tuple(int(round(value)) for value in candidate)
    else:
      reduced = tuple(int(round(q[index].X))
                      for index in range(coefficient_count))
    if reduced is not None:
      full = _lift(reduced)
      for visible_word in range(1 << 13):
        bits = tuple((visible_word >> (12 - index)) & 1
                     for index in range(13))
        input_word = sum(bits[index] << (8 - index) for index in range(9))
        code = sum(bits[9 + index] << (3 - index) for index in range(4))
        valid = code == codes[input_word]
        energies = [evaluate_qubo(full, (*bits, auxiliary))
                    for auxiliary in (0, 1)]
        if min(energies) < 0 or ((min(energies) == 0) != valid):
          raise AssertionError(
            f"lifted relation failed at {visible_word}: {energies}, {valid}"
          )
      verified = True
      status_name = "sat"
    elif args.continuous:
      status_name = "relaxation_sat_unrationalized"

  payload = {
    "format": "cryptoqubo.dyadic-contribution-joint-milp.v1",
    "status": status_name,
    "verified": verified,
    "continuous": args.continuous,
    "coefficient_bound": args.bound,
    "reduced_relation_variables": 11,
    "full_relation_variables": 14,
    "total_logical_variables": 23,
    "radix_variables": 22,
    "auxiliary_variables": 1,
    "decoder_offset": offset,
    "decoder_input_weights": [signal.weight for signal in reversed(inputs)],
    "decoder_state_weights": [512, 256, 128, 64, 0],
    "reduced_coefficients": list(reduced) if reduced is not None else None,
    "coefficients": list(full) if full is not None else None,
    "maximum_absolute_coefficient": (
      max(map(abs, full)) if full is not None else None
    ),
    "nnz": (sum(value != 0 for value in full)
            if full is not None else None),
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
    "status", "verified", "continuous", "coefficient_bound",
    "maximum_absolute_coefficient", "nnz", "node_count",
    "runtime_seconds",
  )}))


if __name__ == "__main__":
  main()

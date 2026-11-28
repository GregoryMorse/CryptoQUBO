#!/usr/bin/env python3
"""Find sparse direct-gate radix formulae for inverse modulo ``2**r``.

The affine coordinates (constant and input bits) cost no nonlinear radix
digits.  Candidate nonlinear coordinates are ANDs of two signed literals and
majorities of three signed literals.  Both graph families have exact direct
quadratic penalties.  A mixed-integer modular regression minimizes how many
of those gate coordinates are needed to express the complete inverse map.

This searches the representation layer, not QUBO coefficients.  Every SAT
result is exhaustively checked as an arithmetic identity before it is saved.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import time


def literal(bit: int, complemented: int) -> int:
  return bit ^ complemented


def gate_value(
    gate: tuple[str, tuple[int, ...], tuple[int, ...]],
    bits: tuple[int, ...],
) -> int:
  kind, inputs, complements = gate
  values = tuple(
    literal(bits[index], complement)
    for index, complement in zip(inputs, complements)
  )
  if kind == "and":
    return values[0] & values[1]
  if kind == "majority":
    return int(sum(values) >= 2)
  raise ValueError(f"unknown gate kind {kind!r}")


def candidates(width: int) -> tuple[
    tuple[str, tuple[int, ...], tuple[int, ...]], ...
]:
  gates = []
  # Complementing every literal complements either gate output.  A constant
  # offset and a negated radix weight absorb that symmetry, so pin the first
  # literal positive.
  for inputs in itertools.combinations(range(width), 2):
    for tail in itertools.product((0, 1), repeat=1):
      gates.append(("and", inputs, (0, *tail)))
  for inputs in itertools.combinations(range(width), 3):
    for tail in itertools.product((0, 1), repeat=2):
      gates.append(("majority", inputs, (0, *tail)))
  return tuple(gates)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("exponent", type=int)
  parser.add_argument("--threads", type=int, default=16)
  parser.add_argument("--timeout", type=float, default=21600)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=32)
  parser.add_argument("--maximum-gates", type=int)
  parser.add_argument(
    "--canonical-remainder",
    action="store_true",
    help=(
      "subtract the exact constant/singleton interpolation and divide the "
      "nonlinear congruence by 64 before solving"
    ),
  )
  parser.add_argument(
    "--required-gates",
    type=Path,
    help=(
      "JSON containing a gates list that must remain as nonzero radix "
      "coordinates; used to test nested cross-width constructors"
    ),
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if args.exponent < 7 or args.exponent > 20:
    parser.error("require 7 <= exponent <= 20")

  import gurobipy as gp

  exponent = args.exponent
  modulus = 1 << exponent
  # Any nonlinear inverse finite difference involving x_i has valuation at
  # least i+4; consequently x_(r-4),...,x_(r-2) are purely affine.  Searching
  # r-4 low inputs therefore captures the complete nonlinear remainder.
  nonlinear_width = exponent - 4
  inputs = tuple(itertools.product((0, 1), repeat=nonlinear_width))
  gate_specs = candidates(nonlinear_width)
  required_specs: set[
    tuple[str, tuple[int, ...], tuple[int, ...]]
  ] = set()
  if args.required_gates is not None:
    required_payload = json.loads(
      args.required_gates.read_text(encoding="utf-8")
    )
    required_specs = {
      (
        str(gate["kind"]),
        tuple(int(value) for value in gate["inputs"]),
        tuple(int(value) for value in gate["complements"]),
      )
      for gate in required_payload["gates"]
    }
    missing = required_specs - set(gate_specs)
    if missing:
      raise ValueError(f"required gates are outside the library: {missing}")
  gate_rows = tuple(
    tuple(gate_value(gate, bits) for gate in gate_specs)
    for bits in inputs
  )
  inverse = tuple(
    pow(
      1 + sum((1 << (index + 1)) * bit
              for index, bit in enumerate(bits)),
      -1,
      modulus,
    )
    for bits in inputs
  )

  # The canonical nonlinear remainder is divisible by 64.  The same
  # constant/singleton subtraction applied to a gate column removes the
  # affine gauge freedom that otherwise makes the full modular regression
  # unnecessarily weak.  If S = sum beta_g H_g (mod 2**(r-6)), then
  #
  #   inverse = c + sum alpha_i*x_i + sum (64*beta_g)*gate_g (mod 2**r)
  #
  # after compensating c and alpha for the subtracted gate interpolants.
  # Thus this is an exact restricted formulation (gate weights divisible by
  # 64), not a heuristic evaluation on fewer input rows.
  target_constant = inverse[0]
  target_singletons = tuple(
    (
      pow(1 + (1 << (index + 1)), -1, modulus)
      - target_constant
    ) % modulus
    for index in range(nonlinear_width)
  )
  scale = 64 if args.canonical_remainder else 1
  regression_modulus = modulus // scale
  if args.canonical_remainder:
    regression_target = []
    for row, bits in enumerate(inputs):
      residual = (
        inverse[row]
        - target_constant
        - sum(target_singletons[index] * bit
              for index, bit in enumerate(bits))
      ) % modulus
      if residual % scale:
        raise AssertionError("canonical inverse residual lost factor 64")
      regression_target.append(residual // scale)
    gate_constants = tuple(column[0] for column in zip(*gate_rows))
    gate_singletons = tuple(
      tuple(
        gate_value(
          gate_specs[gate],
          tuple(
            int(other == index)
            for other in range(nonlinear_width)
          ),
        ) - gate_constants[gate]
        for index in range(nonlinear_width)
      )
      for gate in range(len(gate_specs))
    )
    regression_rows = tuple(
      tuple(
        gate_rows[row][gate]
        - gate_constants[gate]
        - sum(gate_singletons[gate][index] * bit
              for index, bit in enumerate(bits))
        for gate in range(len(gate_specs))
      )
      for row, bits in enumerate(inputs)
    )
  else:
    regression_target = list(inverse)
    regression_rows = gate_rows
    gate_constants = (0,) * len(gate_specs)
    gate_singletons = tuple(
      (0,) * nonlinear_width for _ in gate_specs
    )

  model = gp.Model(f"dyadic_inverse_gate_radix_r{exponent}")
  model.Params.TimeLimit = args.timeout
  model.Params.Threads = args.threads
  model.Params.MIPFocus = 1
  model.Params.Heuristics = 0.25
  model.Params.SoftMemLimit = args.soft_memory_limit_gb
  half = regression_modulus // 2
  constant = None
  affine = None
  if not args.canonical_remainder:
    constant = model.addVar(
      lb=-half, ub=half, vtype=gp.GRB.INTEGER, name="constant"
    )
    affine = model.addVars(
      nonlinear_width,
      lb=-half,
      ub=half,
      vtype=gp.GRB.INTEGER,
      name="affine",
    )
  weights = model.addVars(
    len(gate_specs),
    lb=-half,
    ub=half,
    vtype=gp.GRB.INTEGER,
    name="weight",
  )
  selected = model.addVars(
    len(gate_specs), vtype=gp.GRB.BINARY, name="selected"
  )
  quotients = model.addVars(
    len(inputs),
    lb=-len(gate_specs) - nonlinear_width - 2,
    ub=len(gate_specs) + nonlinear_width + 2,
    vtype=gp.GRB.INTEGER,
    name="quotient",
  )
  for gate in range(len(gate_specs)):
    model.addConstr(weights[gate] <= half * selected[gate])
    model.addConstr(weights[gate] >= -half * selected[gate])
    if gate_specs[gate] in required_specs:
      # A retained coordinate must have a nonzero radix weight.  The sign
      # selector encodes weight <= -1 or weight >= +1.
      sign = model.addVar(vtype=gp.GRB.BINARY, name=f"sign[{gate}]")
      model.addConstr(selected[gate] == 1)
      model.addConstr(
        weights[gate] >= 1 - regression_modulus * (1 - sign)
      )
      model.addConstr(
        weights[gate] <= -1 + regression_modulus * sign
      )
  for row, bits in enumerate(inputs):
    affine_expression = 0
    if not args.canonical_remainder:
      assert constant is not None and affine is not None
      affine_expression = (
        constant
        + gp.quicksum(affine[index] * bit
                      for index, bit in enumerate(bits))
      )
    model.addConstr(
      affine_expression
      + gp.quicksum(weights[gate] * regression_rows[row][gate]
                    for gate in range(len(gate_specs)))
      - regression_target[row]
      == regression_modulus * quotients[row]
    )
  if args.maximum_gates is not None:
    model.addConstr(
      gp.quicksum(selected.values()) <= args.maximum_gates
    )
  model.setObjective(gp.quicksum(selected.values()), gp.GRB.MINIMIZE)
  started = time.perf_counter()
  model.optimize()
  result: dict[str, object] = {
    "exponent": exponent,
    "modulus": modulus,
    "nonlinear_input_width": nonlinear_width,
    "candidate_gates": len(gate_specs),
    "required_gates": len(required_specs),
    "canonical_remainder": args.canonical_remainder,
    "regression_modulus": regression_modulus,
    "status": (
      "sat" if model.SolCount
      else "unsat" if model.Status == gp.GRB.INFEASIBLE
      else "timeout"
    ),
    "solver_status": int(model.Status),
    "seconds": time.perf_counter() - started,
    "best_bound": float(model.ObjBound),
  }
  if model.SolCount:
    active = tuple(
      gate for gate in range(len(gate_specs))
      if selected[gate].X > 0.5
    )
    regression_weights = tuple(
      int(round(weights[gate].X)) for gate in active
    )
    if args.canonical_remainder:
      original_weights = tuple(
        scale * weight for weight in regression_weights
      )
      constant_value = (
        target_constant
        - sum(weight * gate_constants[gate]
              for gate, weight in zip(active, original_weights))
      ) % modulus
      affine_values = tuple(
        (
          target_singletons[index]
          - sum(
            weight * gate_singletons[gate][index]
            for gate, weight in zip(active, original_weights)
          )
        ) % modulus
        for index in range(nonlinear_width)
      )
    else:
      assert constant is not None and affine is not None
      original_weights = regression_weights
      constant_value = int(round(constant.X)) % modulus
      affine_values = tuple(
        int(round(affine[index].X)) % modulus
        for index in range(nonlinear_width)
      )
    active_gates = tuple({
      "kind": gate_specs[gate][0],
      "inputs": list(gate_specs[gate][1]),
      "complements": list(gate_specs[gate][2]),
      "weight": weight % modulus,
    } for gate, weight in zip(active, original_weights))
    # The omitted high input bits have their exact singleton finite
    # differences.  Verify the whole odd residue domain, not just the model's
    # reduced nonlinear table.
    high_affine = tuple(
      (pow(1 + (1 << (index + 1)), -1, modulus) - 1) % modulus
      for index in range(nonlinear_width, exponent - 1)
    )
    all_affine = affine_values + high_affine
    for mask in range(1 << (exponent - 1)):
      bits = tuple(
        (mask >> index) & 1 for index in range(exponent - 1)
      )
      represented = (
        constant_value
        + sum(weight * bit for weight, bit in zip(all_affine, bits))
        + sum(
          int(gate["weight"])
          * gate_value(
            (
              str(gate["kind"]),
              tuple(gate["inputs"]),
              tuple(gate["complements"]),
            ),
            bits,
          )
          for gate in active_gates
        )
      ) % modulus
      residue = 1 + 2 * mask
      if represented != pow(residue, -1, modulus):
        raise AssertionError("saved gate representation failed verification")
    result.update({
      "gate_count": len(active),
      "constant": constant_value,
      "affine_weights": list(all_affine),
      "gates": list(active_gates),
      "verified_odd_residues": 1 << (exponent - 1),
    })
  print(json.dumps(result), flush=True)
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
      json.dumps(result, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
  main()

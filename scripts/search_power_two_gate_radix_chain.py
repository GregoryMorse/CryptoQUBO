#!/usr/bin/env python3
"""Jointly synthesize two nested dyadic inverse radix charts.

Unlike width-by-width optimization, this model selects one union of signed
AND/majority coordinates and fits independent canonical-remainder weights at
two adjacent exponents.  A coordinate used by the parent therefore remains
available to the child, while the objective charges it only once.  This
directly measures transfer complexity rather than local optimum complexity.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import time

from search_power_two_gate_radix_representation import candidates, gate_value


Gate = tuple[str, tuple[int, ...], tuple[int, ...]]


def canonical_problem(
    exponent: int,
    all_gates: tuple[Gate, ...],
) -> dict[str, object]:
  modulus = 1 << exponent
  width = exponent - 4
  inputs = tuple(itertools.product((0, 1), repeat=width))
  available = tuple(
    gate for gate, spec in enumerate(all_gates)
    if max(spec[1]) < width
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
  constant = 1
  singletons = tuple(
    (pow(1 + (1 << (index + 1)), -1, modulus) - 1) % modulus
    for index in range(width)
  )
  target = []
  rows = []
  gate_constants: dict[int, int] = {}
  gate_singletons: dict[int, tuple[int, ...]] = {}
  for gate in available:
    spec = all_gates[gate]
    gate_constants[gate] = gate_value(spec, (0,) * width)
    gate_singletons[gate] = tuple(
      gate_value(
        spec,
        tuple(int(other == index) for other in range(width)),
      ) - gate_constants[gate]
      for index in range(width)
    )
  for inverse_value, bits in zip(inverse, inputs):
    residual = (
      inverse_value
      - constant
      - sum(value * bit for value, bit in zip(singletons, bits))
    ) % modulus
    if residual % 64:
      raise AssertionError("canonical inverse residual lost factor 64")
    target.append(residual // 64)
    rows.append(tuple(
      gate_value(all_gates[gate], bits)
      - gate_constants[gate]
      - sum(value * bit
            for value, bit in zip(gate_singletons[gate], bits))
      for gate in available
    ))
  return {
    "exponent": exponent,
    "modulus": modulus,
    "regression_modulus": modulus // 64,
    "width": width,
    "inputs": inputs,
    "available": available,
    "target": tuple(target),
    "rows": tuple(rows),
    "constant": constant,
    "singletons": singletons,
    "gate_constants": gate_constants,
    "gate_singletons": gate_singletons,
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("parent_exponent", type=int)
  parser.add_argument("--threads", type=int, default=16)
  parser.add_argument("--timeout", type=float, default=3600)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=32)
  parser.add_argument("--maximum-union", type=int)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if not 7 <= args.parent_exponent < 20:
    parser.error("require 7 <= parent exponent < 20")

  import gurobipy as gp

  exponents = (args.parent_exponent, args.parent_exponent + 1)
  child_width = exponents[1] - 4
  all_gates = candidates(child_width)
  problems = tuple(
    canonical_problem(exponent, all_gates) for exponent in exponents
  )

  model = gp.Model(
    f"dyadic_inverse_gate_chain_r{exponents[0]}_r{exponents[1]}"
  )
  model.Params.TimeLimit = args.timeout
  model.Params.Threads = args.threads
  model.Params.MIPFocus = 1
  model.Params.Heuristics = 0.25
  model.Params.SoftMemLimit = args.soft_memory_limit_gb
  selected = model.addVars(
    len(all_gates), vtype=gp.GRB.BINARY, name="union"
  )
  level_weights = []
  for level, problem in enumerate(problems):
    available = problem["available"]
    regression_modulus = int(problem["regression_modulus"])
    half = regression_modulus // 2
    weights = model.addVars(
      len(available), lb=-half, ub=half,
      vtype=gp.GRB.INTEGER, name=f"weight{level}",
    )
    quotients = model.addVars(
      len(problem["inputs"]),
      lb=-2 * len(available) - 2,
      ub=2 * len(available) + 2,
      vtype=gp.GRB.INTEGER,
      name=f"quotient{level}",
    )
    for local, gate in enumerate(available):
      model.addConstr(weights[local] <= half * selected[gate])
      model.addConstr(weights[local] >= -half * selected[gate])
    for row, (features, target) in enumerate(zip(
        problem["rows"], problem["target"]
    )):
      model.addConstr(
        gp.quicksum(
          weights[local] * features[local]
          for local in range(len(available))
        ) - target == regression_modulus * quotients[row]
      )
    level_weights.append(weights)
  if args.maximum_union is not None:
    model.addConstr(
      gp.quicksum(selected.values()) <= args.maximum_union
    )
  model.setObjective(gp.quicksum(selected.values()), gp.GRB.MINIMIZE)
  started = time.perf_counter()
  model.optimize()

  result: dict[str, object] = {
    "exponents": list(exponents),
    "candidate_gates": len(all_gates),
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
    union = tuple(
      gate for gate in range(len(all_gates)) if selected[gate].X > 0.5
    )
    levels = []
    for problem, weights in zip(problems, level_weights):
      exponent = int(problem["exponent"])
      modulus = int(problem["modulus"])
      width = int(problem["width"])
      available = problem["available"]
      local_for_gate = {
        gate: local for local, gate in enumerate(available)
      }
      active = tuple(
        gate for gate in union
        if gate in local_for_gate
        and abs(weights[local_for_gate[gate]].X) > 0.5
      )
      original_weights = tuple(
        64 * int(round(weights[local_for_gate[gate]].X))
        for gate in active
      )
      constant = (
        int(problem["constant"])
        - sum(
          weight * problem["gate_constants"][gate]
          for gate, weight in zip(active, original_weights)
        )
      ) % modulus
      affine = tuple(
        (
          problem["singletons"][index]
          - sum(
            weight * problem["gate_singletons"][gate][index]
            for gate, weight in zip(active, original_weights)
          )
        ) % modulus
        for index in range(width)
      )
      high_affine = tuple(
        (pow(1 + (1 << (index + 1)), -1, modulus) - 1) % modulus
        for index in range(width, exponent - 1)
      )
      all_affine = affine + high_affine
      gates = tuple({
        "kind": all_gates[gate][0],
        "inputs": list(all_gates[gate][1]),
        "complements": list(all_gates[gate][2]),
        "weight": weight % modulus,
      } for gate, weight in zip(active, original_weights))
      for mask in range(1 << (exponent - 1)):
        bits = tuple((mask >> index) & 1
                     for index in range(exponent - 1))
        represented = (
          constant
          + sum(weight * bit for weight, bit in zip(all_affine, bits))
          + sum(
            gate["weight"] * gate_value(
              (
                gate["kind"], tuple(gate["inputs"]),
                tuple(gate["complements"]),
              ), bits,
            )
            for gate in gates
          )
        ) % modulus
        if represented != pow(1 + 2 * mask, -1, modulus):
          raise AssertionError("jointly saved representation failed")
      levels.append({
        "exponent": exponent,
        "gate_count": len(active),
        "constant": constant,
        "affine_weights": list(all_affine),
        "gates": list(gates),
        "verified_odd_residues": 1 << (exponent - 1),
      })
    result.update({
      "union_gate_count": len(union),
      "union_gates": [{
        "kind": all_gates[gate][0],
        "inputs": list(all_gates[gate][1]),
        "complements": list(all_gates[gate][2]),
      } for gate in union],
      "levels": levels,
    })
  rendered = json.dumps(result, indent=2) + "\n"
  print(rendered, end="", flush=True)
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")


if __name__ == "__main__":
  main()

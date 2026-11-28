"""Optimization separation oracle for modular quotient-leaf QUBOs."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence


@dataclass(frozen=True)
class ModularLeafSeparation:
  status: str
  energy: float | None
  row: int | None
  bits: tuple[int, ...] | None
  first: int | None
  second: int | None
  remainder: int | None
  solver_status: int
  objective_bound: float | None


def separate_modular_leaf_qubo(
    modulus: int,
    target: int,
    quotient_weights: Sequence[int],
    coefficients: Sequence[int | float],
    *,
    invalid_only: bool,
    time_limit: float = 60.0,
    threads: int = 1,
) -> ModularLeafSeparation:
  """Globally minimize one fixed-state leaf chart over cared rows.

  ``coefficients`` use constant/linear/lexicographic-pair order on
  ``x_bits + y_bits + quotient_bits``. When ``invalid_only`` is true the
  semantic remainder is constrained to differ from ``target``; otherwise all
  in-range operand pairs are considered. An ``optimal`` result is an exact
  separation decision up to Gurobi's certified mixed-integer optimality
  tolerances. A time-limited result is reported as ``unknown`` even if it has
  an incumbent, because an incumbent cannot certify absence of a violation.
  """
  if modulus < 2:
    raise ValueError("modulus must be at least two")
  if time_limit <= 0 or threads < 1:
    raise ValueError("time_limit and threads must be positive")
  target %= modulus
  qweights = tuple(map(int, quotient_weights))
  if any(weight <= 0 for weight in qweights):
    raise ValueError("quotient weights must be positive")
  width = (modulus - 1).bit_length()
  variable_count = 2 * width + len(qweights)
  expected = 1 + variable_count + variable_count * (variable_count - 1) // 2
  values = tuple(coefficients)
  if len(values) != expected:
    raise ValueError(
      f"expected {expected} QUBO coefficients, received {len(values)}"
    )

  import gurobipy as gp
  from gurobipy import GRB

  model = gp.Model("modular-leaf-separation")
  model.Params.OutputFlag = 0
  model.Params.Threads = int(threads)
  model.Params.TimeLimit = float(time_limit)
  model.Params.NonConvex = 2
  bits = model.addVars(variable_count, vtype=GRB.BINARY, name="z")
  first_value = gp.quicksum((1 << bit) * bits[bit] for bit in range(width))
  second_value = gp.quicksum(
    (1 << bit) * bits[width + bit] for bit in range(width)
  )
  model.addConstr(first_value <= modulus - 1)
  model.addConstr(second_value <= modulus - 1)
  divisor = model.addVar(
    lb=0, ub=max(0, modulus - 2), vtype=GRB.INTEGER, name="divisor"
  )
  remainder = model.addVar(
    lb=0, ub=modulus - 1, vtype=GRB.INTEGER, name="remainder"
  )
  model.addQConstr(
    first_value * second_value == modulus * divisor + remainder
  )
  if invalid_only:
    if target == 0:
      model.addConstr(remainder >= 1)
    elif target == modulus - 1:
      model.addConstr(remainder <= modulus - 2)
    else:
      high = model.addVar(vtype=GRB.BINARY, name="remainder_side")
      model.addGenConstrIndicator(
        high, False, remainder <= target - 1
      )
      model.addGenConstrIndicator(
        high, True, remainder >= target + 1
      )

  objective = gp.QuadExpr(float(values[0]))
  for index in range(variable_count):
    if values[1 + index]:
      objective += float(values[1 + index]) * bits[index]
  position = 1 + variable_count
  for first in range(variable_count):
    for second in range(first + 1, variable_count):
      if values[position]:
        objective += float(values[position]) * bits[first] * bits[second]
      position += 1
  model.setObjective(objective, GRB.MINIMIZE)
  model.optimize()
  status = int(model.Status)
  bound = (
    float(model.ObjBound)
    if status not in (GRB.INFEASIBLE, GRB.INF_OR_UNBD) else None
  )
  if model.SolCount == 0:
    return ModularLeafSeparation(
      "infeasible" if status == GRB.INFEASIBLE else "unknown",
      None, None, None, None, None, None, status, bound,
    )
  assignment = tuple(int(round(bits[index].X)) for index in range(variable_count))
  row = 0
  for bit in assignment:
    row = (row << 1) | bit
  first = sum(assignment[bit] << bit for bit in range(width))
  second = sum(assignment[width + bit] << bit for bit in range(width))
  return ModularLeafSeparation(
    "optimal" if status == GRB.OPTIMAL else "unknown",
    float(model.ObjVal), row, assignment, first, second,
    first * second % modulus, status, bound,
  )


__all__ = ["ModularLeafSeparation", "separate_modular_leaf_qubo"]

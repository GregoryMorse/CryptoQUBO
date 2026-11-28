"""Exact zero-private-auxiliary QUBO synthesis for Boolean gates.

The output bit is part of the gate interface and is therefore not counted as
an auxiliary.  The model searches every integer quadratic coefficient and
proves the lexicographic optimum

``(max |Q|, nnz(Q), ||Q||_1)``

for a fixed physical truth table.  :func:`synthesize_symmetric_gate_zero_aux`
also searches every inequivalent free-NOT gauge of a symmetric gate.  Unlike
the compact symmetric-witness model, a zero-auxiliary certificate or UNSAT
result here is global: there are no hidden state functions to restrict.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import product
from time import perf_counter
from typing import Iterable, Sequence

from compiler.atom_qubo import evaluate_qubo, qubo_features


@dataclass(frozen=True)
class ZeroAuxGateResult:
  status: str
  input_count: int
  accepted_weights: tuple[int, ...]
  input_complements: tuple[int, ...]
  output_complement: bool
  coefficients: tuple[int, ...] | None
  maximum_absolute_coefficient: int | None
  nonzero_coefficients: int | None
  l1_norm: int | None
  optimized_maximum: bool
  optimized_nnz: bool
  optimized_l1: bool
  seconds: float

  def verify(self) -> bool:
    if self.status != "sat" or self.coefficients is None:
      return False
    accepted = set(self.accepted_weights)
    complemented = set(self.input_complements)
    for physical in product((0, 1), repeat=self.input_count + 1):
      semantic_weight = sum(
        bit ^ int(index in complemented)
        for index, bit in enumerate(physical[:-1])
      )
      semantic_output = physical[-1] ^ int(self.output_complement)
      valid = semantic_output == int(semantic_weight in accepted)
      energy = evaluate_qubo(self.coefficients, physical)
      if energy < 0 or (energy == 0) != valid:
        return False
    return True

  def record(self) -> dict:
    return {
      "status": self.status,
      "input_count": self.input_count,
      "accepted_weights": list(self.accepted_weights),
      "input_complements": list(self.input_complements),
      "output_complement": self.output_complement,
      "auxiliary_count": 0,
      "coefficients": (
        list(self.coefficients) if self.coefficients is not None else None
      ),
      "coefficient_order": "constant, linear, lexicographic quadratic pairs",
      "maximum_absolute_coefficient": self.maximum_absolute_coefficient,
      "nonzero_coefficients": self.nonzero_coefficients,
      "l1_norm": self.l1_norm,
      "optimized_maximum": self.optimized_maximum,
      "optimized_nnz": self.optimized_nnz,
      "optimized_l1": self.optimized_l1,
      "verified": self.verify() if self.status == "sat" else None,
      "seconds": self.seconds,
      "proof_scope": (
        "global integer quadratic feasibility for this zero-private-"
        "auxiliary gate and free-NOT gauge"
      ),
    }


def _remaining(model, timeout: float | None, started: float) -> bool:
  if timeout is None:
    return True
  remaining = timeout - (perf_counter() - started)
  if remaining <= 0.01:
    return False
  model.Params.TimeLimit = remaining
  return True


def _solve_gauge(
    input_count: int,
    accepted_weights: tuple[int, ...],
    input_complement_count: int,
    output_complement: bool,
    *,
    timeout: float | None,
    threads: int,
    polish: bool,
    log: bool,
) -> ZeroAuxGateResult:
  import gurobipy as gp
  from gurobipy import GRB

  started = perf_counter()
  variable_count = input_count + 1
  feature_count = 1 + variable_count + variable_count * (variable_count - 1) // 2
  model = gp.Model(
    f"zero_aux_gate_n{input_count}_c{input_complement_count}_"
    f"o{int(output_complement)}"
  )
  model.Params.OutputFlag = int(log)
  model.Params.Threads = threads
  if timeout is not None:
    model.Params.TimeLimit = timeout
  q = model.addVars(
    feature_count, lb=-GRB.INFINITY, ub=GRB.INFINITY,
    vtype=GRB.INTEGER, name="q",
  )
  accepted = set(accepted_weights)
  for physical in product((0, 1), repeat=variable_count):
    semantic_weight = sum(
      bit ^ int(index < input_complement_count)
      for index, bit in enumerate(physical[:-1])
    )
    semantic_output = physical[-1] ^ int(output_complement)
    valid = semantic_output == int(semantic_weight in accepted)
    features = qubo_features(physical)
    energy = gp.quicksum(
      int(active) * q[index]
      for index, active in enumerate(features) if active
    )
    if valid:
      model.addConstr(energy == 0)
    else:
      model.addConstr(energy >= 1)

  maximum = model.addVar(lb=0, vtype=GRB.INTEGER, name="maximum")
  for coefficient in q.values():
    model.addConstr(coefficient <= maximum)
    model.addConstr(coefficient >= -maximum)
  model.setObjective(maximum, GRB.MINIMIZE)
  model.optimize()
  if model.Status == GRB.INFEASIBLE:
    model.dispose()
    return ZeroAuxGateResult(
      "unsat", input_count, accepted_weights,
      tuple(range(input_complement_count)), output_complement,
      None, None, None, None, True, False, False,
      perf_counter() - started,
    )
  if not model.SolCount:
    model.dispose()
    return ZeroAuxGateResult(
      "unknown", input_count, accepted_weights,
      tuple(range(input_complement_count)), output_complement,
      None, None, None, None, False, False, False,
      perf_counter() - started,
    )

  optimized_maximum = model.Status == GRB.OPTIMAL
  optimized_nnz = optimized_l1 = False
  used = absolute = None
  if polish and optimized_maximum and _remaining(model, timeout, started):
    optimum_maximum = int(round(maximum.X))
    model.addConstr(maximum == optimum_maximum)
    used = model.addVars(feature_count, vtype=GRB.BINARY, name="used")
    for index in range(feature_count):
      model.addConstr(q[index] <= optimum_maximum * used[index])
      model.addConstr(q[index] >= -optimum_maximum * used[index])
    model.setObjective(used.sum(), GRB.MINIMIZE)
    model.optimize()
    optimized_nnz = model.Status == GRB.OPTIMAL
  if polish and optimized_nnz and _remaining(model, timeout, started):
    optimum_nnz = int(round(sum(variable.X for variable in used.values())))
    model.addConstr(used.sum() == optimum_nnz)
    absolute = model.addVars(
      feature_count, lb=0, ub=int(round(maximum.X)),
      vtype=GRB.INTEGER, name="absolute",
    )
    for index in range(feature_count):
      model.addConstr(absolute[index] >= q[index])
      model.addConstr(absolute[index] >= -q[index])
    model.setObjective(absolute.sum(), GRB.MINIMIZE)
    model.optimize()
    optimized_l1 = model.Status == GRB.OPTIMAL
  if not model.SolCount:
    model.dispose()
    return ZeroAuxGateResult(
      "unknown", input_count, accepted_weights,
      tuple(range(input_complement_count)), output_complement,
      None, None, None, None, optimized_maximum, optimized_nnz,
      optimized_l1, perf_counter() - started,
    )
  coefficients = tuple(int(round(q[index].X)) for index in range(feature_count))
  maximum_value = max(map(abs, coefficients), default=0)
  result = ZeroAuxGateResult(
    "sat", input_count, accepted_weights,
    tuple(range(input_complement_count)), output_complement,
    coefficients, maximum_value,
    sum(value != 0 for value in coefficients), sum(map(abs, coefficients)),
    optimized_maximum, optimized_nnz, optimized_l1,
    perf_counter() - started,
  )
  model.dispose()
  if not result.verify():
    raise AssertionError("zero-auxiliary gate certificate failed audit")
  return result


def synthesize_symmetric_gate_zero_aux(
    input_count: int,
    accepted_weights: Iterable[int],
    *,
    timeout_per_gauge: float | None = None,
    threads: int = 1,
    polish: bool = True,
    log: bool = False,
) -> ZeroAuxGateResult:
  """Search all inequivalent free-NOT gauges of one symmetric gate."""

  if input_count < 1:
    raise ValueError("input_count must be positive")
  if threads < 1:
    raise ValueError("threads must be positive")
  accepted = tuple(sorted(set(map(int, accepted_weights))))
  if any(weight < 0 or weight > input_count for weight in accepted):
    raise ValueError("accepted weights must lie in 0..input_count")
  results = [
    _solve_gauge(
      input_count, accepted, complement_count, output_complement,
      timeout=timeout_per_gauge, threads=threads, polish=polish, log=log,
    )
    for complement_count in range(input_count + 1)
    for output_complement in (False, True)
  ]
  sat = [result for result in results if result.status == "sat"]
  if sat:
    winner = min(sat, key=lambda result: (
      result.maximum_absolute_coefficient,
      result.nonzero_coefficients,
      result.l1_norm,
      len(result.input_complements),
      result.output_complement,
    ))
    return ZeroAuxGateResult(
      **{
        **winner.__dict__,
        "seconds": sum(result.seconds for result in results),
      }
    )
  status = "unsat" if all(result.status == "unsat" for result in results) \
    else "unknown"
  return ZeroAuxGateResult(
    status, input_count, accepted, (), False, None, None, None, None,
    status == "unsat", False, False,
    sum(result.seconds for result in results),
  )

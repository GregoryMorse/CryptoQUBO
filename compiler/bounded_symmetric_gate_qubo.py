"""Exact bounded-coefficient synthesis for symmetric Boolean gates.

The solver searches a useful middle ground between a fixed closed-form gadget
and an unrestricted truth-table QUBO.  Inputs may be put in a free-NOT gauge;
coefficients are invariant under permutations inside the complemented and
uncomplemented input groups; and the hidden witness is an arbitrary Boolean
codeword depending only on semantic popcount.  Thus the model can discover
non-thermometer state encodings while remaining exponentially smaller than a
raw Boolean-cube formulation.

``unsat`` is exact for the declared coefficient cap, auxiliary count, port
gauge, and permutation-symmetric/functional-witness model.  It is deliberately
not advertised as global QUBO infeasibility.  Every ``sat`` result is expanded
to an ordinary QUBO and exhaustively checked on the full Boolean interface.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from itertools import product
from time import perf_counter
from typing import Iterable, Sequence

from compiler.atom_qubo import (
  AtomQuboEncoding,
  evaluate_qubo,
  qubo_coefficient_count,
  qubo_features,
)
from compiler.symmetric_qubo import SymmetricGateQubo


__all__ = [
  "BoundedSymmetricGateResult",
  "synthesize_bounded_symmetric_gate_qubo",
  "synthesize_bounded_symmetric_gate_portfolio",
]


Orbit = tuple[str | int, ...]


def _positions(variable_count: int) -> tuple[tuple[int, ...], ...]:
  """Coordinates named by the order used by :func:`qubo_features`."""

  return (
    ((),)
    + tuple((index,) for index in range(variable_count))
    + tuple(
      (left, right)
      for left in range(variable_count)
      for right in range(left + 1, variable_count)
    )
  )


def _orbit_key(
    position: tuple[int, ...], input_count: int,
    complement_count: int, auxiliary_count: int,
) -> Orbit:
  output = input_count

  def kind(index: int) -> tuple[str, int | None]:
    if index < complement_count:
      return "A", None
    if index < input_count:
      return "B", None
    if index == output:
      return "Z", None
    auxiliary = index - input_count - 1
    if not 0 <= auxiliary < auxiliary_count:
      raise AssertionError("variable index is outside the declared QUBO")
    return "U", auxiliary

  if not position:
    return ("constant",)
  if len(position) == 1:
    family, label = kind(position[0])
    return ("linear", family) if label is None else ("linear", family, label)
  left, right = kind(position[0]), kind(position[1])
  # Input groups and Z have no labels.  The family sort makes AB, AZ, ...
  # independent of physical coordinate order.  Auxiliary labels remain fixed.
  endpoints = sorted((left, right), key=lambda item: (item[0], item[1] or -1))
  flattened: list[str | int] = ["pair"]
  for family, label in endpoints:
    flattened.append(family)
    if label is not None:
      flattened.append(label)
  return tuple(flattened)


def _metrics(coefficients: Sequence[int]) -> tuple[int, int, int]:
  return (
    max(map(abs, coefficients), default=0),
    sum(value != 0 for value in coefficients),
    sum(map(abs, coefficients)),
  )


@dataclass(frozen=True)
class BoundedSymmetricGateResult:
  status: str
  input_count: int
  accepted_weights: tuple[int, ...]
  auxiliary_count: int
  coefficient_cap: int
  input_complement_count: int
  output_complement: bool
  functional_witness: bool
  coefficients: tuple[int, ...] | None
  witness_by_weight: tuple[int, ...] | None
  maximum_absolute_coefficient: int | None
  nonzero_coefficients: int | None
  l1_norm: int | None
  optimized_maximum: bool
  optimized_nnz: bool
  optimized_l1: bool
  seconds: float
  message: str

  def as_gate(self) -> SymmetricGateQubo:
    if self.status != "sat" or self.coefficients is None \
        or self.witness_by_weight is None:
      raise ValueError("result has no verified QUBO")
    interface_count = self.input_count + 1
    rows = tuple(product((0, 1), repeat=interface_count))
    columns = [list() for _ in range(self.auxiliary_count)]
    complements = set(range(self.input_complement_count))
    accepted = set(self.accepted_weights)
    for row in rows:
      weight = sum(
        1 - bit if index in complements else bit
        for index, bit in enumerate(row[:-1])
      )
      semantic_output = 1 - row[-1] if self.output_complement else row[-1]
      valid = semantic_output == int(weight in accepted)
      witness = self.witness_by_weight[weight] if valid else 0
      for auxiliary in range(self.auxiliary_count):
        columns[auxiliary].append((witness >> auxiliary) & 1)
    construction = (
      "exact bounded permutation-symmetric gate synthesis with functional "
      "popcount witnesses"
    )
    return SymmetricGateQubo(
      AtomQuboEncoding(
        "sat", interface_count, self.auxiliary_count, self.coefficients,
        tuple(tuple(column) for column in columns), (), 0, False, 0, 0,
        construction,
      ),
      self.input_count, self.accepted_weights,
      tuple(range(self.input_complement_count)), self.output_complement,
      self.witness_by_weight, construction,
    )

  def verify(self) -> bool:
    if self.status != "sat":
      return False
    gate = self.as_gate()
    try:
      audit = gate.audit()
    except AssertionError:
      return False
    return bool(audit["verified"]) and (
      audit["max_abs_coefficient"] <= self.coefficient_cap
    )

  def record(self) -> dict:
    return {
      "status": self.status,
      "input_count": self.input_count,
      "accept_mask": sum(1 << weight for weight in self.accepted_weights),
      "accepted_weights": list(self.accepted_weights),
      "auxiliary_count": self.auxiliary_count,
      "coefficient_cap": self.coefficient_cap,
      "input_complement_count": self.input_complement_count,
      "input_complements": list(range(self.input_complement_count)),
      "output_complement": self.output_complement,
      "functional_witness": self.functional_witness,
      "coefficients": list(self.coefficients) if self.coefficients else None,
      "coefficient_order": "constant, linear, lexicographic quadratic pairs",
      "witness_by_weight": (
        list(self.witness_by_weight)
        if self.witness_by_weight is not None else None
      ),
      "maximum_absolute_coefficient": self.maximum_absolute_coefficient,
      "nonzero_coefficients": self.nonzero_coefficients,
      "l1_norm": self.l1_norm,
      "optimized_maximum": self.optimized_maximum,
      "optimized_nnz": self.optimized_nnz,
      "optimized_l1": self.optimized_l1,
      "verified": self.verify() if self.status == "sat" else None,
      "seconds": self.seconds,
      "message": self.message,
    }


def _remaining(model, timeout: float | None, started: float) -> bool:
  if timeout is None:
    return True
  remaining = timeout - (perf_counter() - started)
  if remaining <= 0.01:
    return False
  model.Params.TimeLimit = remaining
  return True


def synthesize_bounded_symmetric_gate_qubo(
    input_count: int,
    accepted_weights: Iterable[int],
    auxiliary_count: int,
    coefficient_cap: int,
    *,
    input_complement_count: int = 0,
    output_complement: bool = False,
    timeout: float | None = None,
    threads: int = 1,
    polish: bool = True,
    log: bool = False,
) -> BoundedSymmetricGateResult:
  """Solve one exact port gauge of the bounded symmetric-gate model."""

  if input_count < 1 or auxiliary_count < 0:
    raise ValueError("input_count must be positive and auxiliaries nonnegative")
  if coefficient_cap < 1:
    raise ValueError("coefficient_cap must be positive")
  if not 0 <= input_complement_count <= input_count:
    raise ValueError("invalid input complement count")
  if threads < 1:
    raise ValueError("threads must be positive")
  if timeout is not None and timeout <= 0:
    raise ValueError("timeout must be positive")
  accepted = tuple(sorted(set(map(int, accepted_weights))))
  if any(weight < 0 or weight > input_count for weight in accepted):
    raise ValueError("accepted weights must lie in 0..input_count")

  try:
    import gurobipy as gp
    from gurobipy import GRB
  except ImportError as error:  # pragma: no cover - environment dependent
    raise RuntimeError("gurobipy is required for exact symmetric synthesis") \
      from error

  started = perf_counter()
  model = gp.Model(
    f"bounded_symmetric_n{input_count}_a{auxiliary_count}_"
    f"c{input_complement_count}_o{int(output_complement)}"
  )
  model.Params.OutputFlag = int(log)
  model.Params.Threads = threads
  if timeout is not None:
    model.Params.TimeLimit = timeout

  variable_count = input_count + 1 + auxiliary_count
  positions = _positions(variable_count)
  orbit_for_position = tuple(
    _orbit_key(
      position, input_count, input_complement_count, auxiliary_count
    )
    for position in positions
  )
  orbits = tuple(dict.fromkeys(orbit_for_position))
  q = {
    orbit: model.addVar(
      lb=-coefficient_cap, ub=coefficient_cap,
      vtype=GRB.INTEGER, name="q_" + "_".join(map(str, orbit)),
    )
    for orbit in orbits
  }
  labels = range(1 << auxiliary_count)
  select = {
    (weight, label): model.addVar(
      vtype=GRB.BINARY, name=f"select_{weight}_{label}"
    )
    for weight in range(input_count + 1)
    for label in labels
  }
  for weight in range(input_count + 1):
    model.addConstr(
      gp.quicksum(select[weight, label] for label in labels) == 1
    )

  # Every expanded feature is Boolean, so this is a deliberately simple and
  # rigorous upper bound even though several features share one orbit value.
  maximum_energy = coefficient_cap * qubo_coefficient_count(variable_count)
  accepted_set = set(accepted)
  for left_weight in range(input_complement_count + 1):
    for right_weight in range(input_count - input_complement_count + 1):
      semantic_weight = input_complement_count - left_weight + right_weight
      physical_inputs = (
        (1,) * left_weight
        + (0,) * (input_complement_count - left_weight)
        + (1,) * right_weight
        + (0,) * (
          input_count - input_complement_count - right_weight
        )
      )
      valid_semantic_output = int(semantic_weight in accepted_set)
      valid_physical_output = (
        1 - valid_semantic_output if output_complement
        else valid_semantic_output
      )
      for physical_output in (0, 1):
        valid = physical_output == valid_physical_output
        for label in labels:
          auxiliary = tuple(
            (label >> index) & 1 for index in range(auxiliary_count)
          )
          features = qubo_features(
            physical_inputs + (physical_output,) + auxiliary
          )
          multiplicity: dict[Orbit, int] = {}
          for active, orbit in zip(features, orbit_for_position):
            if active:
              multiplicity[orbit] = multiplicity.get(orbit, 0) + 1
          energy = gp.quicksum(
            count * q[orbit] for orbit, count in multiplicity.items()
          )
          model.addConstr(energy >= (0 if valid else 1))
          if valid:
            model.addConstr(
              energy <= maximum_energy * (1 - select[semantic_weight, label])
            )

  model.setObjective(0.0)
  model.optimize()
  if model.Status == GRB.INFEASIBLE:
    model.dispose()
    return BoundedSymmetricGateResult(
      "unsat", input_count, accepted, auxiliary_count, coefficient_cap,
      input_complement_count, output_complement, True, None, None,
      None, None, None, False, False, False, perf_counter() - started,
      "exact infeasibility in the declared symmetric functional-witness model",
    )
  if not model.SolCount:
    model.dispose()
    return BoundedSymmetricGateResult(
      "unknown", input_count, accepted, auxiliary_count, coefficient_cap,
      input_complement_count, output_complement, True, None, None,
      None, None, None, False, False, False, perf_counter() - started,
      "solver stopped without a feasibility certificate",
    )

  optimized_maximum = optimized_nnz = optimized_l1 = False
  maximum = None
  used = None
  absolute = None
  if polish and _remaining(model, timeout, started):
    maximum = model.addVar(
      lb=0, ub=coefficient_cap, vtype=GRB.INTEGER, name="maximum"
    )
    for coefficient in q.values():
      model.addConstr(coefficient <= maximum)
      model.addConstr(coefficient >= -maximum)
    model.setObjective(maximum, GRB.MINIMIZE)
    model.optimize()
    optimized_maximum = model.Status == GRB.OPTIMAL

  if polish and model.SolCount and optimized_maximum \
      and _remaining(model, timeout, started):
    optimum_maximum = int(round(maximum.X))
    model.addConstr(maximum == optimum_maximum)
    used = {
      orbit: model.addVar(vtype=GRB.BINARY, name="used_" + str(index))
      for index, orbit in enumerate(orbits)
    }
    for orbit in orbits:
      model.addConstr(q[orbit] <= optimum_maximum * used[orbit])
      model.addConstr(q[orbit] >= -optimum_maximum * used[orbit])
    used_sum = gp.quicksum(used.values())
    model.setObjective(used_sum, GRB.MINIMIZE)
    model.optimize()
    optimized_nnz = model.Status == GRB.OPTIMAL

  if polish and model.SolCount and optimized_nnz \
      and _remaining(model, timeout, started):
    optimum_nnz = int(round(sum(variable.X for variable in used.values())))
    model.addConstr(gp.quicksum(used.values()) == optimum_nnz)
    absolute = {
      orbit: model.addVar(
        lb=0, ub=int(round(maximum.X)), vtype=GRB.INTEGER,
        name="absolute_" + str(index),
      )
      for index, orbit in enumerate(orbits)
    }
    for orbit in orbits:
      model.addConstr(absolute[orbit] >= q[orbit])
      model.addConstr(absolute[orbit] >= -q[orbit])
    model.setObjective(gp.quicksum(absolute.values()), GRB.MINIMIZE)
    model.optimize()
    optimized_l1 = model.Status == GRB.OPTIMAL

  if not model.SolCount:
    model.dispose()
    return BoundedSymmetricGateResult(
      "unknown", input_count, accepted, auxiliary_count, coefficient_cap,
      input_complement_count, output_complement, True, None, None,
      None, None, None, optimized_maximum, optimized_nnz, optimized_l1,
      perf_counter() - started, "polishing lost the feasibility incumbent",
    )
  orbit_values = {orbit: int(round(variable.X)) for orbit, variable in q.items()}
  coefficients = tuple(orbit_values[orbit] for orbit in orbit_for_position)
  witnesses = tuple(
    max(labels, key=lambda label: select[weight, label].X)
    for weight in range(input_count + 1)
  )
  maximum_value, nnz, l1 = _metrics(coefficients)
  model.dispose()
  result = BoundedSymmetricGateResult(
    "sat", input_count, accepted, auxiliary_count, coefficient_cap,
    input_complement_count, output_complement, True, coefficients, witnesses,
    maximum_value, nnz, l1, optimized_maximum, optimized_nnz, optimized_l1,
    perf_counter() - started,
    "verified bounded permutation-symmetric functional-witness QUBO",
  )
  if not result.verify():
    raise AssertionError("bounded symmetric-gate certificate failed audit")
  return result


def synthesize_bounded_symmetric_gate_portfolio(
    input_count: int,
    accepted_weights: Iterable[int],
    auxiliary_count: int,
    coefficient_cap: int,
    *,
    timeout_per_gauge: float | None = None,
    threads: int = 1,
    polish: bool = True,
) -> BoundedSymmetricGateResult:
  """Try every inequivalent input-complement count and output gauge."""

  accepted = tuple(sorted(set(map(int, accepted_weights))))
  results = []
  for complement_count in range(input_count + 1):
    for output_complement in (False, True):
      result = synthesize_bounded_symmetric_gate_qubo(
        input_count, accepted, auxiliary_count, coefficient_cap,
        input_complement_count=complement_count,
        output_complement=output_complement,
        timeout=timeout_per_gauge, threads=threads, polish=polish,
      )
      results.append(result)
  sat = [result for result in results if result.status == "sat"]
  if sat:
    winner = min(sat, key=lambda result: (
      result.maximum_absolute_coefficient,
      result.nonzero_coefficients,
      result.l1_norm,
      result.input_complement_count,
      result.output_complement,
    ))
    return replace(
      winner,
      seconds=sum(result.seconds for result in results),
      message=(
        winner.message + f"; best of {len(results)} exact port gauges"
      ),
    )
  status = "unsat" if all(result.status == "unsat" for result in results) \
    else "unknown"
  seconds = sum(result.seconds for result in results)
  return BoundedSymmetricGateResult(
    status, input_count, accepted, auxiliary_count, coefficient_cap,
    0, False, True, None, None, None, None, None,
    False, False, False, seconds,
    (
      "all port gauges are infeasible in the declared model"
      if status == "unsat" else "at least one port gauge remains unresolved"
    ),
  )

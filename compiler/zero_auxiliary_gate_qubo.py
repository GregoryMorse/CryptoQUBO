"""Exact zero-auxiliary QUBO technology cells for Boolean gates.

For a fixed truth table ``z=f(x)``, direct gate synthesis is a tiny integer
linear problem.  A quadratic coefficient vector ``q`` is required to satisfy

``Q(x, f(x)) = 0`` and ``Q(x, 1-f(x)) >= 1``

on every input row.  These conditions are necessary and sufficient because
there are no witness variables and the output is Boolean.  The implementation
lexicographically minimizes maximum absolute coefficient, nonzero count, and
L1 norm.  Thus an ``unsat`` result under a coefficient cap is a complete result
for the fixed gate relation, not a restricted atom-catalog result.
"""

from __future__ import annotations

from dataclasses import dataclass
from time import perf_counter
from typing import Sequence

from .atom_qubo import evaluate_qubo, qubo_coefficient_count, qubo_features


__all__ = [
  "ZeroAuxiliaryGateQubo",
  "synthesize_zero_auxiliary_gate_qubo",
]


@dataclass(frozen=True)
class ZeroAuxiliaryGateQubo:
  status: str
  input_count: int
  truth_table: tuple[int, ...]
  coefficients: tuple[int, ...] | None
  maximum_absolute_coefficient: int | None
  nonzero_coefficients: int | None
  l1_norm: int | None
  positive_gap: int | None
  coefficient_cap: int | None
  seconds: float
  message: str

  def verify(self) -> bool:
    if self.status != "sat" or self.coefficients is None:
      return False
    wrong_energies = []
    for row, expected in enumerate(self.truth_table):
      inputs = tuple(
        (row >> bit) & 1 for bit in range(self.input_count)
      )
      if evaluate_qubo(self.coefficients, inputs + (expected,)) != 0:
        return False
      wrong = evaluate_qubo(
        self.coefficients, inputs + (1 - expected,),
      )
      if wrong < 1:
        return False
      wrong_energies.append(wrong)
    return min(wrong_energies) == self.positive_gap

  def record(self) -> dict:
    return {
      "status": self.status,
      "input_count": self.input_count,
      "truth_table": list(self.truth_table),
      "coefficients": (
        list(self.coefficients) if self.coefficients is not None else None
      ),
      "maximum_absolute_coefficient": self.maximum_absolute_coefficient,
      "nonzero_coefficients": self.nonzero_coefficients,
      "l1_norm": self.l1_norm,
      "positive_gap": self.positive_gap,
      "coefficient_cap": self.coefficient_cap,
      "seconds": self.seconds,
      "message": self.message,
    }


def _normalize_truth_table(
    truth_table: Sequence[int | bool],
) -> tuple[int, tuple[int, ...]]:
  table = tuple(int(value) for value in truth_table)
  if not table or len(table) & (len(table) - 1):
    raise ValueError("truth table length must be a positive power of two")
  if any(value not in (0, 1) for value in table):
    raise ValueError("truth table values must be Boolean")
  return len(table).bit_length() - 1, table


def _scipy_synthesize(
    input_count: int,
    table: tuple[int, ...],
    coefficient_cap: int | None,
    timeout: float | None,
    started: float,
) -> ZeroAuxiliaryGateQubo:
  """HiGHS fallback for environments where a Gurobi license is unavailable."""

  import numpy as np
  from scipy.optimize import Bounds, LinearConstraint, milp

  variable_count = input_count + 1
  count = qubo_coefficient_count(variable_count)
  base_rows: list[list[float]] = []
  lowers: list[float] = []
  uppers: list[float] = []

  # Phase one variables are q[0:count], maximum.
  for index in range(count):
    row = [0.0] * (count + 1)
    row[index], row[-1] = 1.0, -1.0
    base_rows.append(row); lowers.append(-np.inf); uppers.append(0.0)
    row = [0.0] * (count + 1)
    row[index], row[-1] = -1.0, -1.0
    base_rows.append(row); lowers.append(-np.inf); uppers.append(0.0)
  semantic_features = []
  for raw, expected in enumerate(table):
    inputs = tuple((raw >> bit) & 1 for bit in range(input_count))
    correct = qubo_features(inputs + (expected,))
    wrong = qubo_features(inputs + (1 - expected,))
    semantic_features.append((correct, wrong))
    base_rows.append([*map(float, correct), 0.0])
    lowers.append(0.0); uppers.append(0.0)
    base_rows.append([*map(float, wrong), 0.0])
    lowers.append(1.0); uppers.append(np.inf)
  objective = np.zeros(count + 1)
  objective[-1] = 1.0
  upper_maximum = np.inf if coefficient_cap is None else coefficient_cap
  options = {"disp": False}
  if timeout is not None:
    options["time_limit"] = timeout
  first = milp(
    objective,
    integrality=np.ones(count + 1, dtype=np.uint8),
    bounds=Bounds(
      np.array([-np.inf] * count + [0.0]),
      np.array([np.inf] * count + [upper_maximum]),
    ),
    constraints=LinearConstraint(
      np.asarray(base_rows), np.asarray(lowers), np.asarray(uppers),
    ),
    options=options,
  )
  if first.status == 2:
    return ZeroAuxiliaryGateQubo(
      "unsat", input_count, table, None, None, None, None, None,
      coefficient_cap, perf_counter() - started,
      (
        "complete direct-gate infeasibility proof"
        + (
          f" at max-|Q| <= {coefficient_cap}"
          if coefficient_cap is not None else " at every coefficient scale"
        )
      ),
    )
  if first.x is None:
    return ZeroAuxiliaryGateQubo(
      "unknown", input_count, table, None, None, None, None, None,
      coefficient_cap, perf_counter() - started,
      "HiGHS stopped without a certificate",
    )
  optimum_maximum = int(round(first.x[-1]))

  # Phase two/three variables are q, absolute(q), and used(q).
  total = 3 * count
  rows: list[list[float]] = []
  lower: list[float] = []
  upper: list[float] = []
  for correct, wrong in semantic_features:
    row = [0.0] * total
    row[:count] = map(float, correct)
    rows.append(row); lower.append(0.0); upper.append(0.0)
    row = [0.0] * total
    row[:count] = map(float, wrong)
    rows.append(row); lower.append(1.0); upper.append(np.inf)
  for index in range(count):
    # abs_i >= q_i and abs_i >= -q_i.
    row = [0.0] * total
    row[index], row[count + index] = 1.0, -1.0
    rows.append(row); lower.append(-np.inf); upper.append(0.0)
    row = [0.0] * total
    row[index], row[count + index] = -1.0, -1.0
    rows.append(row); lower.append(-np.inf); upper.append(0.0)
    # q_i is zero unless used_i is one.
    row = [0.0] * total
    row[index], row[2 * count + index] = 1.0, -optimum_maximum
    rows.append(row); lower.append(-np.inf); upper.append(0.0)
    row = [0.0] * total
    row[index], row[2 * count + index] = -1.0, -optimum_maximum
    rows.append(row); lower.append(-np.inf); upper.append(0.0)
  lower_bounds = np.array(
    [-optimum_maximum] * count + [0.0] * count + [0.0] * count
  )
  upper_bounds = np.array(
    [optimum_maximum] * count
    + [optimum_maximum] * count + [1.0] * count
  )
  objective = np.zeros(total)
  objective[2 * count:] = 1.0
  second = milp(
    objective,
    integrality=np.ones(total, dtype=np.uint8),
    bounds=Bounds(lower_bounds, upper_bounds),
    constraints=LinearConstraint(
      np.asarray(rows), np.asarray(lower), np.asarray(upper),
    ),
    options=options,
  )
  if second.x is None:
    return ZeroAuxiliaryGateQubo(
      "unknown", input_count, table, None, None, None, None, None,
      coefficient_cap, perf_counter() - started,
      "HiGHS secondary nnz optimization did not resolve",
    )
  optimum_nnz = int(round(sum(second.x[2 * count:])))
  nnz_row = [0.0] * total
  nnz_row[2 * count:] = [1.0] * count
  rows.append(nnz_row); lower.append(float(optimum_nnz)); upper.append(float(optimum_nnz))
  objective = np.zeros(total)
  objective[count:2 * count] = 1.0
  third = milp(
    objective,
    integrality=np.ones(total, dtype=np.uint8),
    bounds=Bounds(lower_bounds, upper_bounds),
    constraints=LinearConstraint(
      np.asarray(rows), np.asarray(lower), np.asarray(upper),
    ),
    options=options,
  )
  if third.x is None:
    return ZeroAuxiliaryGateQubo(
      "unknown", input_count, table, None, None, None, None, None,
      coefficient_cap, perf_counter() - started,
      "HiGHS secondary L1 optimization did not resolve",
    )
  values = tuple(int(round(value)) for value in third.x[:count])
  wrong_energies = []
  for raw, expected in enumerate(table):
    inputs = tuple((raw >> bit) & 1 for bit in range(input_count))
    wrong_energies.append(evaluate_qubo(values, inputs + (1 - expected,)))
  result = ZeroAuxiliaryGateQubo(
    "sat", input_count, table, values, max(map(abs, values)),
    sum(value != 0 for value in values), sum(map(abs, values)),
    min(wrong_energies), coefficient_cap, perf_counter() - started,
    "globally optimized direct zero-auxiliary gate QUBO (HiGHS)",
  )
  if not result.verify():
    raise AssertionError("HiGHS direct gate certificate failed exhaustive audit")
  return result


def synthesize_zero_auxiliary_gate_qubo(
    truth_table: Sequence[int | bool],
    *,
    coefficient_cap: int | None = None,
    timeout: float | None = None,
    threads: int = 1,
    backend: str = "scipy",
) -> ZeroAuxiliaryGateQubo:
  """Return the lexicographically best direct QUBO for ``z=f(x)``.

  The objective order is ``max|Q|``, ``nnz``, then ``L1``.  When
  ``coefficient_cap`` is supplied, infeasibility is a complete proof that no
  integer direct gate QUBO exists at that cap.  Without a cap, infeasibility
  proves that no zero-auxiliary ideal QUBO exists at any rational/integer
  coefficient scale.
  """

  if coefficient_cap is not None and coefficient_cap < 1:
    raise ValueError("coefficient_cap must be positive")
  if timeout is not None and timeout <= 0:
    raise ValueError("timeout must be positive")
  if threads < 1:
    raise ValueError("threads must be positive")
  if backend not in ("scipy", "gurobi"):
    raise ValueError("backend must be 'scipy' or 'gurobi'")
  input_count, table = _normalize_truth_table(truth_table)
  variable_count = input_count + 1
  coefficient_count = qubo_coefficient_count(variable_count)
  started = perf_counter()
  if backend == "scipy":
    return _scipy_synthesize(
      input_count, table, coefficient_cap, timeout, started,
    )
  try:
    import gurobipy as gp
    model = gp.Model(f"zero_aux_gate_{input_count}")
  except Exception:
    return _scipy_synthesize(
      input_count, table, coefficient_cap, timeout, started,
    )
  model.Params.OutputFlag = 0
  model.Params.Threads = threads
  if timeout is not None:
    model.Params.TimeLimit = timeout
  coefficients = model.addVars(
    coefficient_count,
    lb=-gp.GRB.INFINITY,
    ub=gp.GRB.INFINITY,
    vtype=gp.GRB.INTEGER,
    name="q",
  )
  maximum = model.addVar(
    lb=0,
    ub=(coefficient_cap if coefficient_cap is not None else gp.GRB.INFINITY),
    vtype=gp.GRB.INTEGER,
    name="maximum",
  )
  for index in range(coefficient_count):
    model.addConstr(coefficients[index] <= maximum)
    model.addConstr(coefficients[index] >= -maximum)
  for row, expected in enumerate(table):
    inputs = tuple((row >> bit) & 1 for bit in range(input_count))
    correct = qubo_features(inputs + (expected,))
    wrong = qubo_features(inputs + (1 - expected,))
    model.addConstr(gp.quicksum(
      correct[index] * coefficients[index]
      for index in range(coefficient_count)
    ) == 0)
    model.addConstr(gp.quicksum(
      wrong[index] * coefficients[index]
      for index in range(coefficient_count)
    ) >= 1)
  model.setObjective(maximum, gp.GRB.MINIMIZE)
  model.optimize()
  if model.Status == gp.GRB.INFEASIBLE:
    elapsed = perf_counter() - started
    model.dispose()
    return ZeroAuxiliaryGateQubo(
      "unsat", input_count, table, None, None, None, None, None,
      coefficient_cap, elapsed,
      (
        "complete direct-gate infeasibility proof"
        + (
          f" at max-|Q| <= {coefficient_cap}"
          if coefficient_cap is not None else " at every coefficient scale"
        )
      ),
    )
  if not model.SolCount:
    elapsed = perf_counter() - started
    model.dispose()
    return ZeroAuxiliaryGateQubo(
      "unknown", input_count, table, None, None, None, None, None,
      coefficient_cap, elapsed, "solver stopped without a certificate",
    )
  optimum_maximum = int(round(maximum.X))
  model.addConstr(maximum == optimum_maximum)
  absolute = model.addVars(
    coefficient_count, lb=0, ub=optimum_maximum,
    vtype=gp.GRB.INTEGER, name="absolute",
  )
  used = model.addVars(coefficient_count, vtype=gp.GRB.BINARY, name="used")
  for index in range(coefficient_count):
    model.addConstr(absolute[index] >= coefficients[index])
    model.addConstr(absolute[index] >= -coefficients[index])
    model.addConstr(coefficients[index] <= optimum_maximum * used[index])
    model.addConstr(coefficients[index] >= -optimum_maximum * used[index])
  used_sum = used.sum()
  model.setObjective(used_sum, gp.GRB.MINIMIZE)
  model.optimize()
  if not model.SolCount:
    elapsed = perf_counter() - started
    model.dispose()
    return ZeroAuxiliaryGateQubo(
      "unknown", input_count, table, None, None, None, None, None,
      coefficient_cap, elapsed, "secondary nnz optimization did not resolve",
    )
  optimum_nnz = int(round(used_sum.getValue()))
  model.addConstr(used_sum == optimum_nnz)
  absolute_sum = absolute.sum()
  model.setObjective(absolute_sum, gp.GRB.MINIMIZE)
  model.optimize()
  if not model.SolCount:
    elapsed = perf_counter() - started
    model.dispose()
    return ZeroAuxiliaryGateQubo(
      "unknown", input_count, table, None, None, None, None, None,
      coefficient_cap, elapsed, "secondary L1 optimization did not resolve",
    )
  values = tuple(
    int(round(coefficients[index].X)) for index in range(coefficient_count)
  )
  wrong_energies = []
  for row, expected in enumerate(table):
    inputs = tuple((row >> bit) & 1 for bit in range(input_count))
    wrong_energies.append(evaluate_qubo(values, inputs + (1 - expected,)))
  result = ZeroAuxiliaryGateQubo(
    "sat", input_count, table, values,
    max(map(abs, values)), sum(value != 0 for value in values),
    sum(map(abs, values)), min(wrong_energies), coefficient_cap,
    perf_counter() - started,
    "globally optimized direct zero-auxiliary gate QUBO",
  )
  model.dispose()
  if not result.verify():
    raise AssertionError("direct gate certificate failed exhaustive audit")
  return result

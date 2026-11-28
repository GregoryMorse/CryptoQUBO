"""SAT/Farkas search for one unrestricted auxiliary refinement bit.

A scaffold supplies several known auxiliary Boolean functions.  SAT chooses one
additional truth column freely on the satisfying semantic rows.  A persistent
continuous QUBO model checks global exposure.  Exact Farkas supports become
partial clauses saying that at least one implicated refinement value must flip.
No integer coefficient variables or formula catalogue are used.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from time import perf_counter
from itertools import product
from typing import Callable, Hashable, Sequence

from .atom_qubo import _predicate_table, qubo_coefficient_count, qubo_features
from .global_exposure_qubo import (
  FixedWitnessQubo,
  _energy_vector,
  _integer_coefficients,
  _lifted_bits,
  synthesize_fixed_witness_qubo,
  verify_fixed_witness_qubo,
)

__all__ = [
  "OneBitRefinementConflict",
  "OneBitRefinementResult",
  "synthesize_one_bit_refinement_qubo",
]


@dataclass(frozen=True)
class OneBitRefinementConflict:
  choices: tuple[tuple[int, int], ...]
  lower_rows: tuple[int, ...]


@dataclass(frozen=True)
class OneBitRefinementResult:
  status: str
  encoding: FixedWitnessQubo | None
  refinement_column: tuple[int, ...]
  conflicts: tuple[OneBitRefinementConflict, ...]
  sat_iterations: int
  coefficient_checks: int
  lower_rows: int
  elapsed: float
  message: str


def _make_solver(name: str):
  from pysat.solvers import Solver

  candidates = [name]
  if name == "cadical":
    candidates = ["cadical195", "cadical153", "cadical103"]
  for candidate in candidates:
    try:
      return Solver(name=candidate), candidate
    except Exception:
      pass
  raise RuntimeError(f"no SAT backend is available from {candidates}")


def _exact_farkas_support(active, coefficient_count: int):
  """Recover a basic Farkas ray from its active 0/1 moment rows."""

  count = len(active)
  if not count:
    return None
  normalization = max(range(count), key=lambda index: abs(active[index][3]))
  # A simplex basic ray normally has a one-dimensional nullspace, but the
  # moment matrix has many more coefficient rows than active columns.  The
  # original exact elimination carried every redundant row and dominated
  # wide-refinement runs.  Pivoted QR is used only to *select* a likely
  # independent row basis; the resulting rational vector is still verified
  # against every exact moment below, so numerical rank selection cannot make
  # an invalid certificate sound.
  selected_equations: tuple[int, ...] | None = None
  if count > 8 and coefficient_count > count:
    try:
      import numpy as np
      from scipy.linalg import qr

      moment = np.asarray(
        [[item[2][column] for item in active]
         for column in range(coefficient_count)],
        dtype=np.float64,
      )
      _basis, triangular, pivots = qr(
        moment.T, mode="economic", pivoting=True, check_finite=False
      )
      diagonal = np.abs(np.diag(triangular))
      tolerance = (
        max(moment.shape) * np.finfo(np.float64).eps
        * (float(diagonal.max()) if diagonal.size else 0.0)
      )
      rank = int(np.count_nonzero(diagonal > tolerance))
      if rank == count - 1:
        selected_equations = tuple(map(int, pivots[:rank]))
    except Exception:
      selected_equations = None
  equation_indices = (
    selected_equations
    if selected_equations is not None
    else tuple(range(coefficient_count))
  )
  equations = [
    [*(Fraction(item[2][column]) for item in active), Fraction(0)]
    for column in equation_indices
  ]
  normalized = [Fraction(0)] * (count + 1)
  normalized[normalization] = Fraction(1)
  normalized[-1] = Fraction(1)
  equations.append(normalized)
  pivot_row = 0
  pivots = []
  for column in range(count):
    selected = next(
      (row for row in range(pivot_row, len(equations))
       if equations[row][column]),
      None,
    )
    if selected is None:
      continue
    equations[pivot_row], equations[selected] = (
      equations[selected], equations[pivot_row]
    )
    pivot = equations[pivot_row][column]
    equations[pivot_row] = [value / pivot for value in equations[pivot_row]]
    for row in range(pivot_row + 1, len(equations)):
      multiplier = equations[row][column]
      if multiplier:
        equations[row] = [
          value - multiplier * basis
          for value, basis in zip(equations[row], equations[pivot_row])
        ]
    pivots.append(column)
    pivot_row += 1
  if len(pivots) != count:
    return None
  weights = [Fraction(0)] * count
  for row, column in reversed(tuple(enumerate(pivots))):
    weights[column] = equations[row][-1] - sum(
      equations[row][later] * weights[later]
      for later in range(column + 1, count)
    )

  def signs_hold(candidate):
    return all(
      weight <= 0 if kind == "lower" else weight >= 0
      for weight, (kind, _row, _features, _dual, _rhs) in zip(candidate, active)
    )

  if not signs_hold(weights):
    weights = [-value for value in weights]
  if not signs_hold(weights):
    return None
  moments = [Fraction(0)] * coefficient_count
  rhs = Fraction(0)
  for weight, (_kind, _row, features, _dual, row_rhs) in zip(weights, active):
    for column, feature in enumerate(features):
      moments[column] += weight * feature
    rhs += weight * row_rhs
  if any(moments) or rhs >= 0:
    return None
  upper_rows = tuple(sorted(
    row for weight, (kind, row, _features, _dual, _rhs)
    in zip(weights, active) if weight and kind == "upper"
  ))
  lower_rows = tuple(sorted(
    row for weight, (kind, row, _features, _dual, _rhs)
    in zip(weights, active) if weight and kind == "lower"
  ))
  if not upper_rows:
    return None
  return upper_rows, lower_rows


def _basic_exact_farkas_support(active, coefficient_count: int):
  """Select and exactly verify an extreme ray of a degenerate Farkas cone.

  ``_exact_farkas_support`` is intentionally strict: it accepts a support only
  when normalization makes the moment-nullspace solution unique.  An IIS can
  nevertheless contain a multidimensional ray cone.  This helper uses a
  secondary continuous LP to choose a minimum-mass extreme ray, then passes
  only its support back through the ordinary exact rational verifier.
  """

  if not active:
    return None
  try:
    import gurobipy as gp
    from gurobipy import GRB
  except ImportError:
    return None
  model = gp.Model("basic-exact-farkas-ray")
  model.Params.OutputFlag = 0
  model.Params.Threads = 1
  model.Params.Method = 0
  magnitudes = [
    model.addVar(lb=0, name=f"ray_{index}") for index in range(len(active))
  ]
  signs = tuple(
    -1 if item[0] == "lower" else 1 for item in active
  )
  for column in range(coefficient_count):
    terms = [
      signs[index] * magnitude
      for index, (magnitude, item) in enumerate(zip(magnitudes, active))
      if item[2][column]
    ]
    if terms:
      model.addConstr(gp.quicksum(terms) == 0)
  contradiction = gp.quicksum(
    magnitude * int(item[4])
    for magnitude, item in zip(magnitudes, active)
    if item[0] == "lower" and item[4]
  )
  model.addConstr(contradiction == 1)
  model.setObjective(gp.quicksum(magnitudes), GRB.MINIMIZE)
  model.optimize()
  if model.Status != GRB.OPTIMAL:
    model.dispose()
    return None
  support = [
    item for magnitude, item in zip(magnitudes, active)
    if magnitude.X > 1e-8
  ]
  model.dispose()
  return _exact_farkas_support(support, coefficient_count)


def _sparse_exact_farkas_support(
  active,
  coefficient_count: int,
  *,
  trials: int,
  threads: int,
  seed: int,
):
  """Search the complete active dual cone for a small exact ray support."""
  if trials <= 0 or not active:
    return None
  import gurobipy as gp
  from gurobipy import GRB
  import numpy as np
  from scipy import sparse

  model = gp.Model("sparse-refinement-farkas-ray")
  model.Params.OutputFlag = 0
  model.Params.Threads = int(threads)
  model.Params.Method = 0
  magnitudes = model.addMVar(len(active), lb=0.0, name="ray")
  signed = sparse.csr_matrix(np.asarray([
    tuple((-1 if item[0] == "lower" else 1) * value
          for value in item[2])
    for item in active
  ], dtype=np.float64))
  model.addMConstr(
    signed.T, magnitudes, GRB.EQUAL,
    np.zeros(coefficient_count, dtype=np.float64),
  )
  contradiction = np.asarray([
    int(item[4]) if item[0] == "lower" else 0 for item in active
  ], dtype=np.float64)
  model.addConstr(contradiction @ magnitudes == 1.0)
  rng = np.random.default_rng(seed)
  best = None
  best_size = len(active) + 1
  try:
    for _trial in range(trials):
      costs = rng.lognormal(0.0, 1.25, len(active))
      model.setObjective(costs @ magnitudes, GRB.MINIMIZE)
      model.optimize()
      if model.Status != GRB.OPTIMAL:
        continue
      values = np.asarray(magnitudes.X, dtype=np.float64)
      candidate = [
        item for value, item in zip(values, active) if value > 1e-8
      ]
      support = _exact_farkas_support(candidate, coefficient_count)
      if support is None:
        support = _basic_exact_farkas_support(candidate, coefficient_count)
      if support is None:
        continue
      size = len(support[0]) + len(support[1])
      if size < best_size:
        best = support
        best_size = size
  finally:
    model.dispose()
  return best


def synthesize_one_bit_refinement_qubo(
  predicate: Callable[..., bool] | Sequence[bool],
  input_count: int,
  scaffold_columns: Sequence[Sequence[int | bool]],
  *,
  refinement_partition: Sequence[Hashable] | None = None,
  fixed_refinement_values: Sequence[tuple[int, int]] = (),
  initial_conflicts: Sequence[OneBitRefinementConflict] = (),
  seed_column: Sequence[int | bool] | None = None,
  maximum_seed_distance: int | None = None,
  trade_hyperedges: Sequence[Sequence[int]] = (),
  sat_solver: str = "cadical",
  time_limit: float | None = None,
  maximum_iterations: int = 100_000,
  cut_batch_size: int = 1024,
  max_denominator: int = 1_000_000,
  minimize_conflicts: bool = True,
  sparse_ray_trials: int = 0,
  sparse_ray_seed: int = 31_031,
  expand_unit_circuits: bool = False,
  progress: Callable[[str, dict[str, int | float]], None] | None = None,
  care_mask: Sequence[int | bool] | None = None,
  threads: int = 1,
) -> OneBitRefinementResult:
  """Search all Boolean refinements of a fixed auxiliary scaffold."""

  import gurobipy as gp
  from gurobipy import GRB
  import numpy as np

  table = _predicate_table(predicate, input_count)
  care = (
    tuple(True for _ in table)
    if care_mask is None else tuple(map(bool, care_mask))
  )
  if len(care) != len(table):
    raise ValueError("care_mask must have 2**input_count rows")
  if any(value and not cared for value, cared in zip(table, care)):
    raise ValueError("every true predicate row must be cared")
  if threads < 1:
    raise ValueError("threads must be positive")
  if sparse_ray_trials < 0:
    raise ValueError("sparse_ray_trials must be nonnegative")
  scaffold = tuple(tuple(int(value) for value in column)
                   for column in scaffold_columns)
  if any(len(column) != 1 << input_count for column in scaffold):
    raise ValueError("scaffold columns must have 2**input_count rows")
  true_rows = tuple(index for index, value in enumerate(table) if value)
  if not true_rows:
    raise ValueError("an empty relation needs no refinement")
  if refinement_partition is None:
    group_for_row = {row: row for row in true_rows}
  else:
    if len(refinement_partition) != 1 << input_count:
      raise ValueError("refinement_partition has the wrong length")
    group_for_row = {row: refinement_partition[row] for row in true_rows}
  groups = tuple(dict.fromkeys(group_for_row[row] for row in true_rows))
  representative = {
    group: next(row for row in true_rows if group_for_row[row] == group)
    for group in groups
  }
  refinement_position = {group: index + 1 for index, group in enumerate(groups)}
  auxiliary_count = len(scaffold) + 1
  variable_count = input_count + auxiliary_count
  coefficient_count = qubo_coefficient_count(variable_count)
  lifted_bits = _lifted_bits(variable_count)
  false_lifted = np.repeat(
    np.asarray(care, dtype=bool) & np.logical_not(np.asarray(table)),
    1 << auxiliary_count,
  )
  started = perf_counter()

  solver, actual_solver = _make_solver(sat_solver)
  solver.add_clause([-refinement_position[groups[0]]])
  fixed_by_group: dict[Hashable, int] = {}
  for original, bit in fixed_refinement_values:
    original = int(original)
    bit = int(bit)
    if original not in group_for_row or bit not in (0, 1):
      raise ValueError("fixed refinement values must select true rows and bits")
    group = group_for_row[original]
    if group in fixed_by_group and fixed_by_group[group] != bit:
      raise ValueError("fixed refinement values conflict within a group")
    fixed_by_group[group] = bit
  for group, bit in fixed_by_group.items():
    variable = refinement_position[group]
    solver.add_clause([variable if bit else -variable])
  if seed_column is not None:
    if len(seed_column) != 1 << input_count:
      raise ValueError("seed column has the wrong length")
    for group in groups:
      values = {int(seed_column[row]) for row in true_rows
                if group_for_row[row] == group}
      if len(values) != 1:
        raise ValueError("seed_column is not constant on its refinement group")
    phases = [
      refinement_position[group] if seed_column[representative[group]]
      else -refinement_position[group]
      for group in groups
    ]
    solver.set_phases(phases)
    if maximum_seed_distance is not None:
      if maximum_seed_distance < 0:
        raise ValueError("maximum_seed_distance must be nonnegative")
      from pysat.card import CardEnc, EncType

      mismatches = [
        -refinement_position[group] if seed_column[representative[group]]
        else refinement_position[group]
        for group in groups
      ]
      cardinality = CardEnc.atmost(
        lits=mismatches,
        bound=maximum_seed_distance,
        top_id=len(groups),
        encoding=EncType.seqcounter,
      )
      for clause in cardinality.clauses:
        solver.add_clause(clause)
  elif maximum_seed_distance is not None:
    raise ValueError("maximum_seed_distance requires seed_column")
  else:
    solver.set_phases([-refinement_position[group] for group in groups])

  trade_clauses = 0
  for edge in trade_hyperedges:
    edge = tuple(int(row) for row in edge)
    if not edge or any(row not in group_for_row for row in edge):
      raise ValueError("every trade row must be a true semantic row")
    scaffold_syndrome = tuple(
      sum(column[row] for row in edge) & 1 for column in scaffold
    )
    if any(scaffold_syndrome):
      continue
    parity_variables: dict[int, int] = {}
    for row in edge:
      variable = refinement_position[group_for_row[row]]
      parity_variables[variable] = parity_variables.get(variable, 0) ^ 1
    variables = tuple(sorted(
      variable for variable, odd in parity_variables.items() if odd
    ))
    if not variables:
      solver.add_clause([])
      trade_clauses += 1
      continue
    # The free coordinate must have odd XOR on an otherwise-zero syndrome.
    # Forbid every even assignment; edge width is four in the intended use.
    for assignment in product((0, 1), repeat=len(variables)):
      if sum(assignment) & 1:
        continue
      solver.add_clause([
        -variable if bit else variable
        for variable, bit in zip(variables, assignment)
      ])
      trade_clauses += 1

  conflicts = []
  conflict_keys = set()
  for conflict in initial_conflicts:
    selected_by_group: dict[Hashable, int] = {}
    tautology = False
    for original, bit in conflict.choices:
      group = group_for_row[original]
      if group in selected_by_group and selected_by_group[group] != bit:
        tautology = True
        break
      selected_by_group[group] = bit
    if tautology:
      continue
    choices = tuple(sorted(
      (representative[group], bit)
      for group, bit in selected_by_group.items()
    ))
    solver.add_clause([
      -refinement_position[group_for_row[original]]
      if bit else refinement_position[group_for_row[original]]
      for original, bit in choices
    ])
    stored = OneBitRefinementConflict(choices, conflict.lower_rows)
    conflicts.append(stored)
    conflict_keys.add(choices)

  model = gp.Model("one-bit-refinement-exposure")
  model.Params.OutputFlag = 0
  model.Params.Threads = int(threads)
  model.Params.Method = 1
  model.Params.DualReductions = 0
  model.Params.InfUnbdInfo = 1
  coefficients = [model.addVar(lb=-GRB.INFINITY, name=f"q_{index}")
                  for index in range(coefficient_count)]
  model.setObjective(0.0)

  feature_cache = {}

  def features(row_index: int):
    if row_index not in feature_cache:
      feature_cache[row_index] = qubo_features(tuple(
        int(value) for value in lifted_bits[row_index]
      ))
    return feature_cache[row_index]

  def expression(row_index: int):
    return gp.quicksum(
      feature * coefficient
      for feature, coefficient in zip(features(row_index), coefficients)
      if feature
    )

  lower_constraints = {}

  def add_lower(row_index: int):
    if row_index in lower_constraints:
      return
    rhs = 1 if false_lifted[row_index] else 0
    lower_constraints[row_index] = model.addConstr(
      expression(row_index) >= rhs, name=f"lower_{row_index}"
    )

  # Both possible selected witness rows always need nonnegativity.  A spread of
  # initial false rows avoids spending the first models rediscovering Q=0.
  witness_lifted = {}
  for original in true_rows:
    base = 0
    for column in scaffold:
      base = (base << 1) | column[original]
    for bit in (0, 1):
      row_index = (original << auxiliary_count) | (base << 1) | bit
      witness_lifted[original, bit] = row_index
      add_lower(row_index)
  false_indices = np.flatnonzero(false_lifted)
  initial_stride = max(1, len(false_indices) // 1024)
  for row in false_indices[::initial_stride][:1024]:
    add_lower(int(row))
  for conflict in initial_conflicts:
    for row in conflict.lower_rows:
      add_lower(row)

  upper_constraints = {}
  for original in true_rows:
    for bit in (0, 1):
      row_index = witness_lifted[original, bit]
      upper_constraints[original, bit] = model.addConstr(
        expression(row_index) <= GRB.INFINITY,
        name=f"upper_{original}_{bit}",
      )
  model.update()

  coefficient_checks = 0
  completed_iterations = 0
  last_column: tuple[int, ...] = ()
  try:
    for sat_iteration in range(1, maximum_iterations + 1):
      completed_iterations = sat_iteration
      elapsed = perf_counter() - started
      if time_limit is not None and elapsed >= time_limit:
        break
      if not solver.solve():
        return OneBitRefinementResult(
          "scaffold-unsat", None, (), tuple(conflicts), sat_iteration,
          coefficient_checks, len(lower_constraints), elapsed,
          f"{actual_solver} excluded every one-bit refinement",
        )
      positive = {literal for literal in solver.get_model() if literal > 0}
      selected_bits = {
        row: int(refinement_position[group_for_row[row]] in positive)
        for row in true_rows
      }
      current_column = [0] * (1 << input_count)
      for original, bit in selected_bits.items():
        current_column[original] = bit
      last_column = tuple(current_column)
      for original in true_rows:
        selected = selected_bits[original]
        upper_constraints[original, selected].RHS = 0
        upper_constraints[original, 1 - selected].RHS = GRB.INFINITY

      while True:
        if time_limit is not None:
          remaining = time_limit - (perf_counter() - started)
          if remaining <= 0:
            break
          model.Params.TimeLimit = max(0.01, remaining)
        model.optimize()
        coefficient_checks += 1
        if model.Status == GRB.INFEASIBLE:
          active = []
          for row_index, constraint in lower_constraints.items():
            dual = float(constraint.FarkasDual)
            if dual:
              active.append((
                "lower", row_index, features(row_index), dual,
                int(false_lifted[row_index]),
              ))
          for original in true_rows:
            bit = selected_bits[original]
            constraint = upper_constraints[original, bit]
            dual = float(constraint.FarkasDual)
            if dual:
              active.append((
                "upper", witness_lifted[original, bit],
                features(witness_lifted[original, bit]), dual, 0,
              ))
          support = None
          if sparse_ray_trials:
            complete_active = [
              (
                "lower", row_index, features(row_index), 1.0,
                int(false_lifted[row_index]),
              )
              for row_index in lower_constraints
            ] + [
              (
                "upper", witness_lifted[original, selected_bits[original]],
                features(witness_lifted[original, selected_bits[original]]),
                1.0, 0,
              )
              for original in true_rows
            ]
            support = _sparse_exact_farkas_support(
              complete_active, coefficient_count,
              trials=sparse_ray_trials, threads=threads,
              seed=sparse_ray_seed + coefficient_checks,
            )
          if minimize_conflicts and support is None:
            # An LP IIS is a much smaller contradictory row system than an
            # arbitrary dual ray.  Its moment rows have a one-dimensional
            # signed nullspace in the nondegenerate case, which is recovered
            # and checked exactly by the same rational routine below.
            model.computeIIS()
            iis_active = []
            for row_index, constraint in lower_constraints.items():
              if constraint.IISConstr:
                iis_active.append((
                  "lower", row_index, features(row_index), 1.0,
                  int(false_lifted[row_index]),
                ))
            for original in true_rows:
              bit = selected_bits[original]
              constraint = upper_constraints[original, bit]
              if constraint.IISConstr:
                iis_active.append((
                  "upper", witness_lifted[original, bit],
                  features(witness_lifted[original, bit]), 1.0, 0,
                ))
            if support is None:
              support = _exact_farkas_support(iis_active, coefficient_count)
            if support is None:
              # An IIS need not expose a one-dimensional Farkas cone.  Select
              # an extreme ray of the degenerate cone and verify its support
              # again over exact rationals before learning from it.
              support = _basic_exact_farkas_support(
                iis_active, coefficient_count
              )
          if support is None:
            support = _exact_farkas_support(active, coefficient_count)
          if support is None:
            support = _basic_exact_farkas_support(
              active, coefficient_count
            )
          if support is None:
            return OneBitRefinementResult(
              "unknown", None, last_column, tuple(conflicts), sat_iteration,
              coefficient_checks, len(lower_constraints),
              perf_counter() - started,
              "could not exactly reconstruct the refinement Farkas ray",
            )
          upper_rows, lower_rows = support
          inverse = {
            lifted: (original, bit)
            for (original, bit), lifted in witness_lifted.items()
          }
          expanded_conflicts = []
          if expand_unit_circuits and len(upper_rows) == len(lower_rows):
            upper_feature_sum = tuple(
              sum(features(row)[column] for row in upper_rows)
              for column in range(coefficient_count)
            )
            lower_feature_sum = tuple(
              sum(features(row)[column] for row in lower_rows)
              for column in range(coefficient_count)
            )
            if upper_feature_sum == lower_feature_sum:
              upper_base = tuple(
                tuple(map(int, lifted_bits[row][:-1])) for row in upper_rows
              )
              lower_base = tuple(
                tuple(map(int, lifted_bits[row][:-1])) for row in lower_rows
              )

              def selected_moment(rows, mask):
                return (mask.bit_count(),) + tuple(
                  sum(row[column] for index, row in enumerate(rows)
                      if (mask >> index) & 1)
                  for column in range(len(rows[0]))
                )

              lower_moments = {}
              for mask in range(1 << len(lower_rows)):
                lower_moments.setdefault(
                  selected_moment(lower_base, mask), mask
                )
              for upper_mask in range(1 << len(upper_rows)):
                moment = selected_moment(upper_base, upper_mask)
                if moment not in lower_moments:
                  continue
                lower_mask = lower_moments[moment]
                raw = tuple(
                  (inverse[row][0], (upper_mask >> index) & 1)
                  for index, row in enumerate(upper_rows)
                )
                selected_by_group = {}
                tautology = False
                for original, bit in raw:
                  group = group_for_row[original]
                  if (group in selected_by_group
                      and selected_by_group[group] != bit):
                    tautology = True
                    break
                  selected_by_group[group] = bit
                if tautology:
                  continue
                expanded_choices = tuple(sorted(
                  (representative[group], bit)
                  for group, bit in selected_by_group.items()
                ))
                expanded_lower = tuple(
                  (row & ~1) | ((lower_mask >> index) & 1)
                  for index, row in enumerate(lower_rows)
                )
                expanded_conflicts.append(OneBitRefinementConflict(
                  expanded_choices, expanded_lower
                ))
          if expanded_conflicts:
            added = 0
            for conflict in expanded_conflicts:
              if conflict.choices in conflict_keys:
                continue
              solver.add_clause([
                -refinement_position[group_for_row[original]]
                if bit else refinement_position[group_for_row[original]]
                for original, bit in conflict.choices
              ])
              for row in conflict.lower_rows:
                add_lower(row)
              conflicts.append(conflict)
              conflict_keys.add(conflict.choices)
              added += 1
            if added:
              model.update()
              if progress is not None:
                progress("unit-circuit-conflicts", {
                  "elapsed": perf_counter() - started,
                  "sat_iteration": sat_iteration,
                  "coefficient_checks": coefficient_checks,
                  "conflicts": len(conflicts),
                  "circuit_upper_rows": len(upper_rows),
                  "circuit_lower_rows": len(lower_rows),
                  "expanded_conflicts": added,
                  "trade_clauses": trade_clauses,
                })
              break
          raw_choices = tuple(sorted(inverse[row] for row in upper_rows))
          group_choices = {
            group_for_row[original]: bit for original, bit in raw_choices
          }
          choices = tuple(sorted(
            (representative[group], bit)
            for group, bit in group_choices.items()
          ))
          clause = [
            -refinement_position[group_for_row[original]]
            if bit else refinement_position[group_for_row[original]]
            for original, bit in choices
          ]
          solver.add_clause(clause)
          stored = OneBitRefinementConflict(choices, lower_rows)
          conflicts.append(stored)
          conflict_keys.add(choices)
          if progress is not None:
            progress("refinement-conflict", {
              "elapsed": perf_counter() - started,
              "sat_iteration": sat_iteration,
              "coefficient_checks": coefficient_checks,
              "conflicts": len(conflicts),
              "choice_width": len(choices),
              "lower_support": len(lower_rows),
              "trade_clauses": trade_clauses,
            })
          break
        if model.Status not in (GRB.OPTIMAL, GRB.SUBOPTIMAL):
          return OneBitRefinementResult(
            "unknown", None, last_column, tuple(conflicts), sat_iteration,
            coefficient_checks, len(lower_constraints),
            perf_counter() - started,
            f"Gurobi stopped with status {model.Status}",
          )
        floating = tuple(value.X for value in coefficients)
        energies = np.zeros(lifted_bits.shape[0], dtype=np.float64)
        energies += floating[0]
        energies += lifted_bits @ np.asarray(
          floating[1:1 + variable_count], dtype=np.float64
        )
        position = 1 + variable_count
        for first in range(variable_count):
          first_bits = lifted_bits[:, first]
          for second in range(first + 1, variable_count):
            value = floating[position]
            if abs(value) > 1e-14:
              energies += value * first_bits * lifted_bits[:, second]
            position += 1
        deficits = np.maximum(-energies, 0.0)
        deficits[false_lifted] = np.maximum(
          1.0 - energies[false_lifted], 0.0
        )
        for original, bit in selected_bits.items():
          deficits[witness_lifted[original, bit]] = 0
        violating = np.flatnonzero(deficits > 1e-7)
        if violating.size:
          ordered = violating[
            np.argsort(deficits[violating])[-cut_batch_size:]
          ]
          before = len(lower_constraints)
          for row in ordered:
            add_lower(int(row))
          if len(lower_constraints) == before:
            return OneBitRefinementResult(
              "unknown", None, last_column, tuple(conflicts), sat_iteration,
              coefficient_checks, len(lower_constraints),
              perf_counter() - started, "separation stalled numerically",
            )
          model.update()
          continue

        integers = _integer_coefficients(coefficients, max_denominator)
        column = [0] * (1 << input_count)
        for original, bit in selected_bits.items():
          column[original] = bit
        encoding = FixedWitnessQubo(
          "sat", input_count, auxiliary_count, integers,
          scaffold + (tuple(column),), sat_iteration,
          len(lower_constraints), perf_counter() - started, "provisional",
        )
        valid, message = verify_fixed_witness_qubo(
          predicate, encoding, care_mask=care
        )
        if valid:
          encoding = FixedWitnessQubo(
            "sat", input_count, auxiliary_count, integers,
            scaffold + (tuple(column),), sat_iteration,
            len(lower_constraints), perf_counter() - started, message,
          )
          return OneBitRefinementResult(
            "sat", encoding, tuple(column), tuple(conflicts), sat_iteration,
            coefficient_checks, len(lower_constraints),
            perf_counter() - started,
            "SAT chose the refinement and exact global verification passed",
          )
        # A zero-objective feasibility basis can be numerically ill
        # conditioned even when the selected face is genuinely exposable.
        # Re-solve this one fixed witness with an L1 coefficient objective;
        # that picks a small point on the same continuous cone and is accepted
        # only after the ordinary exact exhaustive verifier succeeds.
        recovery_limit = None
        if time_limit is not None:
          recovery_limit = max(0.01, time_limit - (perf_counter() - started))
        recovered = synthesize_fixed_witness_qubo(
          predicate,
          input_count,
          scaffold + (tuple(column),),
          time_limit=recovery_limit,
          maximum_iterations=1000,
          cut_batch_size=cut_batch_size,
          max_denominator=max_denominator,
          care_mask=care,
          threads=threads,
        )
        if recovered.status == "sat":
          return OneBitRefinementResult(
            "sat", recovered, tuple(column), tuple(conflicts), sat_iteration,
            coefficient_checks, len(lower_constraints),
            perf_counter() - started,
            "SAT chose the refinement and L1 exact recovery passed",
          )
        exact = _energy_vector(integers, lifted_bits)
        exact_bad = np.flatnonzero(
          (exact < 0) | (false_lifted & (exact < 1))
        )
        before = len(lower_constraints)
        for row in exact_bad[:cut_batch_size]:
          add_lower(int(row))
        if len(lower_constraints) == before:
          return OneBitRefinementResult(
            "unknown", None, last_column, tuple(conflicts), sat_iteration,
            coefficient_checks, len(lower_constraints),
            perf_counter() - started,
            "exact reconstruction failed without a new separating row",
          )
        model.update()
    # Preserve a labeling satisfying every learned SAT clause even when the
    # final checked candidate was just excluded at the time boundary.  This is
    # a useful warm start for the complete mixed Boolean/linear formulation.
    if solver.solve():
      positive = {literal for literal in solver.get_model() if literal > 0}
      pending = [0] * (1 << input_count)
      for row in true_rows:
        pending[row] = int(
          refinement_position[group_for_row[row]] in positive
        )
      last_column = tuple(pending)
    return OneBitRefinementResult(
      "unknown", None, last_column, tuple(conflicts), completed_iterations,
      coefficient_checks, len(lower_constraints), perf_counter() - started,
      "one-bit refinement search reached its bound",
    )
  finally:
    solver.delete()
    model.dispose()

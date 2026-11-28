"""SAT/Farkas search for several unrestricted auxiliary refinement bits.

SAT owns only the finite witness codebook.  For each proposed codebook a
persistent continuous LP asks whether one quadratic polynomial exposes those
witnesses globally.  An exact Farkas certificate turns an infeasible proposal
into a clause forbidding the implicated combination of witness labels.

This is the multi-bit counterpart of :mod:`compiler.refinement_cegar_qubo`.
Keeping the Boolean codebook outside Gurobi avoids a large mixed-integer model
whose indicator constraints otherwise dominate two-bit refinement searches.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import product
from time import perf_counter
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
from .refinement_cegar_qubo import (
  _basic_exact_farkas_support,
  _exact_farkas_support,
  _make_solver,
)

__all__ = [
  "MultiBitRefinementConflict",
  "MultiBitRefinementResult",
  "synthesize_multibit_refinement_qubo",
]


def _xor_output_clauses(
  variables: Sequence[int], output: int
) -> tuple[tuple[int, ...], ...]:
  """CNF clauses defining ``output`` as the parity of ``variables``."""

  if len(variables) < 2 or output < 1:
    raise ValueError("an XOR output needs at least two inputs")
  return tuple(
    tuple(
      [-variable if bit else variable
       for variable, bit in zip(variables, assignment)]
      + [output if sum(assignment) & 1 else -output]
    )
    for assignment in product((0, 1), repeat=len(variables))
  )


def _lex_leq_clauses(
  first: Sequence[int], second: Sequence[int], next_variable: int
) -> tuple[tuple[tuple[int, ...], ...], int]:
  """CNF for lexicographic ordering of two equally sized Boolean columns."""

  if len(first) != len(second) or not first:
    raise ValueError("lexicographic columns must have equal positive width")
  clauses = []
  prefix_equal = None
  for position, (left, right) in enumerate(zip(first, second)):
    clauses.append(
      (-left, right)
      if prefix_equal is None
      else (-prefix_equal, -left, right)
    )
    if position + 1 == len(first):
      continue
    following = next_variable
    next_variable += 1
    if prefix_equal is None:
      clauses.extend((
        (-following, -left, right),
        (-following, left, -right),
        (left, right, following),
        (-left, -right, following),
      ))
    else:
      clauses.extend((
        (-following, prefix_equal),
        (-following, -left, right),
        (-following, left, -right),
        (-prefix_equal, left, right, following),
        (-prefix_equal, -left, -right, following),
      ))
    prefix_equal = following
  return tuple(clauses), next_variable


@dataclass(frozen=True)
class MultiBitRefinementConflict:
  choices: tuple[tuple[int, int], ...]
  lower_rows: tuple[int, ...]


@dataclass(frozen=True)
class MultiBitRefinementResult:
  status: str
  encoding: FixedWitnessQubo | None
  refinement_columns: tuple[tuple[int, ...], ...]
  conflicts: tuple[MultiBitRefinementConflict, ...]
  sat_iterations: int
  coefficient_checks: int
  lower_rows: int
  elapsed: float
  message: str


def synthesize_multibit_refinement_qubo(
  predicate: Callable[..., bool] | Sequence[bool],
  input_count: int,
  scaffold_columns: Sequence[Sequence[int | bool]],
  free_bit_count: int,
  *,
  witness_rows: Sequence[int] | None = None,
  refinement_partition: Sequence[Hashable] | None = None,
  initial_conflicts: Sequence[MultiBitRefinementConflict] = (),
  seed_columns: Sequence[Sequence[int | bool]] | None = None,
  minimum_seed_distance: int = 0,
  maximum_seed_distance: int | None = None,
  optimize_seed_distance: bool = False,
  break_coordinate_symmetry: bool = True,
  trade_hyperedges: Sequence[Sequence[int]] = (),
  sat_solver: str = "cadical",
  time_limit: float | None = None,
  maximum_iterations: int = 100_000,
  cut_batch_size: int = 4096,
  max_denominator: int = 1_000_000,
  minimize_conflicts: bool = True,
  progress: Callable[[str, dict[str, int | float]], None] | None = None,
) -> MultiBitRefinementResult:
  """Search a complete ``free_bit_count``-bit witness refinement.

  Seed distance counts changed *labels*, not changed individual bits.  Every
  returned SAT result is rationally reconstructed and exhaustively verified.
  UNSAT under a finite seed-distance interval is reported as
  ``seed-distance-unsat`` and is not a lower bound for the unrestricted
  relation.

  ``witness_rows`` may select a subset of the predicate's true rows.  Those
  rows must receive zero-energy labels, every false semantic row remains
  strictly positive, and the complete lifted cube remains nonnegative.  An
  unsatisfiable result therefore proves that the full relation cannot have a
  refinement of this width.  Omitted true rows are deliberately don't-care
  zero fibers, not false rows.
  """

  if free_bit_count < 1:
    raise ValueError("free_bit_count must be positive")
  if maximum_iterations < 1 or cut_batch_size < 1:
    raise ValueError("iteration and cut batch bounds must be positive")

  import gurobipy as gp
  from gurobipy import GRB
  import numpy as np

  table = _predicate_table(predicate, input_count)
  scaffold = tuple(
    tuple(int(value) for value in column) for column in scaffold_columns
  )
  if any(len(column) != 1 << input_count for column in scaffold):
    raise ValueError("scaffold columns must have 2**input_count rows")
  if any(value not in (0, 1) for column in scaffold for value in column):
    raise ValueError("scaffold columns must be Boolean")
  all_true_rows = tuple(index for index, value in enumerate(table) if value)
  if not all_true_rows:
    raise ValueError("an empty relation needs no refinement")
  if witness_rows is None:
    true_rows = all_true_rows
  else:
    true_rows = tuple(dict.fromkeys(map(int, witness_rows)))
    if not true_rows:
      raise ValueError("witness_rows must select at least one true row")
    if any(row < 0 or row >= len(table) or not table[row] for row in true_rows):
      raise ValueError("every witness row must satisfy the predicate")
  true_row_set = frozenset(true_rows)
  subset_search = len(true_rows) != len(all_true_rows)
  exposure_care = tuple(
    (not expected) or row in true_row_set
    for row, expected in enumerate(table)
  )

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

  variable_for = {}
  next_variable = 1
  for group in groups:
    for coordinate in range(free_bit_count):
      variable_for[group, coordinate] = next_variable
      next_variable += 1

  auxiliary_count = len(scaffold) + free_bit_count
  variable_count = input_count + auxiliary_count
  coefficient_count = qubo_coefficient_count(variable_count)
  lifted_bits = _lifted_bits(variable_count)
  false_lifted = np.repeat(
    np.logical_not(np.asarray(table)), 1 << auxiliary_count
  )
  started = perf_counter()

  if optimize_seed_distance:
    from pysat.examples.rc2 import RC2
    from pysat.formula import WCNF

    class DistanceOptimizer:
      def __init__(self):
        self.formula = WCNF()
        self.optimizer = None
        self.model = None
        self.cost = None

      def add_clause(self, clause):
        if self.optimizer is None:
          self.formula.append(list(clause))
        else:
          self.optimizer.add_clause(list(clause))

      def add_soft_clause(self, clause, weight=1):
        if self.optimizer is not None:
          raise RuntimeError("soft clauses must precede distance optimization")
        self.formula.append(list(clause), weight=weight)

      def set_phases(self, _phases):
        # RC2's core-guided objective replaces a phase-only preference.
        return None

      def solve(self):
        if self.optimizer is None:
          self.optimizer = RC2(
            self.formula, adapt=True, exhaust=True, incr=True
          )
        self.model = self.optimizer.compute()
        self.cost = None if self.model is None else self.optimizer.cost
        return self.model is not None

      def get_model(self):
        return self.model

      def delete(self):
        if self.optimizer is not None:
          self.optimizer.delete()

    solver = DistanceOptimizer()
    actual_solver = "RC2 minimum-label-distance"
  else:
    solver, actual_solver = _make_solver(sat_solver)
  # Translation of every free label is a codebook symmetry.
  for coordinate in range(free_bit_count):
    solver.add_clause([-variable_for[groups[0], coordinate]])

  seed_labels: dict[Hashable, int] | None = None
  if seed_columns is not None:
    seeds = tuple(
      tuple(int(value) for value in column) for column in seed_columns
    )
    if len(seeds) != free_bit_count:
      raise ValueError("seed_columns must contain free_bit_count columns")
    if any(len(column) != 1 << input_count for column in seeds):
      raise ValueError("seed columns must have 2**input_count rows")
    if break_coordinate_symmetry:
      seeds = tuple(sorted(
        seeds, key=lambda column: tuple(column[row] for row in true_rows)
      ))
    seed_labels = {}
    phases = []
    for group in groups:
      rows = tuple(row for row in true_rows if group_for_row[row] == group)
      labels = {
        sum(
          seeds[coordinate][row] << (free_bit_count - 1 - coordinate)
          for coordinate in range(free_bit_count)
        )
        for row in rows
      }
      if len(labels) != 1:
        raise ValueError("seed columns are not constant on a refinement group")
      label = labels.pop()
      seed_labels[group] = label
      for coordinate in range(free_bit_count):
        bit = (label >> (free_bit_count - 1 - coordinate)) & 1
        variable = variable_for[group, coordinate]
        phases.append(variable if bit else -variable)
    solver.set_phases(phases)
  else:
    if minimum_seed_distance or maximum_seed_distance is not None:
      raise ValueError("seed-distance bounds require seed_columns")
    solver.set_phases([
      -variable_for[group, coordinate]
      for group in groups for coordinate in range(free_bit_count)
    ])

  if optimize_seed_distance and seed_labels is None:
    raise ValueError("distance optimization requires seed_columns")
  if optimize_seed_distance and minimum_seed_distance:
    raise ValueError("distance optimization starts at the global minimum")
  if seed_labels is not None and (
    optimize_seed_distance
    or minimum_seed_distance
    or maximum_seed_distance is not None
  ):

    maximum = (
      len(groups) if maximum_seed_distance is None else maximum_seed_distance
    )
    if not 0 <= minimum_seed_distance <= maximum <= len(groups):
      raise ValueError("seed-distance bounds are outside the valid range")
    mismatches = []
    for group in groups:
      mismatch = next_variable
      next_variable += 1
      differences = []
      label = seed_labels[group]
      for coordinate in range(free_bit_count):
        variable = variable_for[group, coordinate]
        seed_bit = (label >> (free_bit_count - 1 - coordinate)) & 1
        difference = -variable if seed_bit else variable
        differences.append(difference)
        # A differing coordinate implies a differing label.
        solver.add_clause([-difference, mismatch])
      # A differing label implies at least one differing coordinate.
      solver.add_clause([-mismatch, *differences])
      mismatches.append(mismatch)
    if optimize_seed_distance:
      for mismatch in mismatches:
        solver.add_soft_clause([-mismatch], weight=1)
    else:
      from pysat.card import CardEnc, EncType

      at_most = CardEnc.atmost(
        lits=mismatches,
        bound=maximum,
        top_id=next_variable - 1,
        encoding=EncType.seqcounter,
      )
      for clause in at_most.clauses:
        solver.add_clause(clause)
      next_variable = at_most.nv + 1
      if minimum_seed_distance:
        at_least = CardEnc.atleast(
          lits=mismatches,
          bound=minimum_seed_distance,
          top_id=next_variable - 1,
          encoding=EncType.seqcounter,
        )
        for clause in at_least.clauses:
          solver.add_clause(clause)
        next_variable = at_least.nv + 1

  symmetry_clauses = 0

  def add_lex_leq(first: Sequence[int], second: Sequence[int]) -> None:
    """Constrain one Boolean column to be lexicographically no greater."""

    nonlocal next_variable, symmetry_clauses
    clauses, next_variable = _lex_leq_clauses(
      first, second, next_variable
    )
    for clause in clauses:
      solver.add_clause(clause)
    symmetry_clauses += len(clauses)

  if break_coordinate_symmetry and free_bit_count > 1:
    columns = tuple(
      tuple(variable_for[group, coordinate] for group in groups)
      for coordinate in range(free_bit_count)
    )
    for first, second in zip(columns, columns[1:]):
      add_lex_leq(first, second)

  trade_clauses = 0
  active_trades = 0

  def parity_literal(raw_variables: Sequence[int]) -> int | None:
    """Return a literal equal to the XOR of ``raw_variables``.

    Moment trades only need the parity of a free coordinate on their rows.
    The old encoding enumerated every joint assignment of every coordinate,
    which used exponentially many clauses in ``free_bit_count``.  Encoding
    each coordinate parity separately takes at most ``2**trade_width``
    clauses plus one final disjunction and is linear in the number of free
    coordinates.  Repeated variables cancel over GF(2).
    """

    nonzero = []
    for variable in dict.fromkeys(raw_variables):
      if raw_variables.count(variable) & 1:
        nonzero.append(variable)
    if not nonzero:
      return None
    if len(nonzero) == 1:
      return nonzero[0]

    nonlocal next_variable, trade_clauses
    output = next_variable
    next_variable += 1
    for clause in _xor_output_clauses(nonzero, output):
      solver.add_clause(clause)
      trade_clauses += 1
    return output

  for raw_edge in trade_hyperedges:
    edge = tuple(int(row) for row in raw_edge)
    if not edge or any(row not in group_for_row for row in edge):
      raise ValueError("every trade row must be a true semantic row")
    if any(sum(column[row] for row in edge) & 1 for column in scaffold):
      continue
    active_trades += 1
    parity_literals = []
    for coordinate in range(free_bit_count):
      literal = parity_literal(tuple(
        variable_for[group_for_row[row], coordinate] for row in edge
      ))
      if literal is not None:
        parity_literals.append(literal)
    # At least one auxiliary coordinate must break the moment trade.
    solver.add_clause(parity_literals)
    trade_clauses += 1

  def conflict_clause(choices):
    clause = []
    for original, label in choices:
      group = group_for_row[original]
      for coordinate in range(free_bit_count):
        variable = variable_for[group, coordinate]
        bit = (label >> (free_bit_count - 1 - coordinate)) & 1
        clause.append(-variable if bit else variable)
    return clause

  conflicts = []
  for conflict in initial_conflicts:
    selected_by_group: dict[Hashable, int] = {}
    tautology = False
    for original, label in conflict.choices:
      group = group_for_row[original]
      if group in selected_by_group and selected_by_group[group] != label:
        tautology = True
        break
      selected_by_group[group] = label
    if tautology:
      continue
    choices = tuple(sorted(
      (representative[group], label)
      for group, label in selected_by_group.items()
    ))
    solver.add_clause(conflict_clause(choices))
    conflicts.append(MultiBitRefinementConflict(
      choices, tuple(conflict.lower_rows)
    ))

  model = gp.Model("multibit-refinement-exposure")
  model.Params.OutputFlag = 0
  model.Params.Threads = 1
  model.Params.Method = 1
  model.Params.DualReductions = 0
  model.Params.InfUnbdInfo = 1
  coefficients = [
    model.addVar(lb=-GRB.INFINITY, name=f"q_{index}")
    for index in range(coefficient_count)
  ]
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

  witness_lifted = {}
  for original in true_rows:
    scaffold_label = 0
    for column in scaffold:
      scaffold_label = (scaffold_label << 1) | column[original]
    for label in range(1 << free_bit_count):
      row_index = (
        (original << auxiliary_count)
        | (scaffold_label << free_bit_count)
        | label
      )
      witness_lifted[original, label] = row_index
      add_lower(row_index)

  false_indices = np.flatnonzero(false_lifted)
  initial_stride = max(1, len(false_indices) // 1024)
  for row in false_indices[::initial_stride][:1024]:
    add_lower(int(row))
  for conflict in initial_conflicts:
    for row in conflict.lower_rows:
      add_lower(int(row))

  upper_constraints = {}
  for original in true_rows:
    for label in range(1 << free_bit_count):
      row_index = witness_lifted[original, label]
      upper_constraints[original, label] = model.addConstr(
        expression(row_index) <= GRB.INFINITY,
        name=f"upper_{original}_{label}",
      )
  model.update()

  coefficient_checks = 0
  completed_iterations = 0
  try:
    for sat_iteration in range(1, maximum_iterations + 1):
      completed_iterations = sat_iteration
      if time_limit is not None and perf_counter() - started >= time_limit:
        break
      if not solver.solve():
        distance_bounded = (
          not optimize_seed_distance
          and (
            minimum_seed_distance > 0
            or maximum_seed_distance is not None
          )
        )
        if distance_bounded:
          return MultiBitRefinementResult(
            "seed-distance-unsat", None, (), tuple(conflicts), sat_iteration,
            coefficient_checks, len(lower_constraints),
            perf_counter() - started,
            f"{actual_solver} excluded seed-label distances in "
            f"[{minimum_seed_distance}, "
            f"{maximum_seed_distance if maximum_seed_distance is not None else 'unbounded'}]",
          )
        return MultiBitRefinementResult(
          ("witness-subset-unsat" if subset_search else "scaffold-unsat"),
          None, (), tuple(conflicts), sat_iteration,
          coefficient_checks, len(lower_constraints), perf_counter() - started,
          f"{actual_solver} excluded every multi-bit refinement"
          + (" of the selected witness rows" if subset_search else ""),
        )
      optimized_distance = (
        solver.cost if optimize_seed_distance else None
      )
      if (
        optimize_seed_distance
        and maximum_seed_distance is not None
        and optimized_distance > maximum_seed_distance
      ):
        return MultiBitRefinementResult(
          "seed-distance-unsat", None, (), tuple(conflicts), sat_iteration,
          coefficient_checks, len(lower_constraints), perf_counter() - started,
          f"exact conflicts raised the minimum seed distance to "
          f"{optimized_distance}",
        )

      positive = {literal for literal in solver.get_model() if literal > 0}
      selected_labels = {}
      for row in true_rows:
        group = group_for_row[row]
        label = 0
        for coordinate in range(free_bit_count):
          label = (
            (label << 1)
            | int(variable_for[group, coordinate] in positive)
          )
        selected_labels[row] = label
      for original in true_rows:
        selected = selected_labels[original]
        for label in range(1 << free_bit_count):
          upper_constraints[original, label].RHS = (
            0 if label == selected else GRB.INFINITY
          )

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
            label = selected_labels[original]
            constraint = upper_constraints[original, label]
            dual = float(constraint.FarkasDual)
            if dual:
              lifted = witness_lifted[original, label]
              active.append((
                "upper", lifted, features(lifted), dual, 0,
              ))
          support = None
          if minimize_conflicts:
            model.computeIIS()
            iis_active = []
            for row_index, constraint in lower_constraints.items():
              if constraint.IISConstr:
                iis_active.append((
                  "lower", row_index, features(row_index), 1.0,
                  int(false_lifted[row_index]),
                ))
            for original in true_rows:
              label = selected_labels[original]
              constraint = upper_constraints[original, label]
              if constraint.IISConstr:
                lifted = witness_lifted[original, label]
                iis_active.append((
                  "upper", lifted, features(lifted), 1.0, 0,
                ))
            support = _exact_farkas_support(
              iis_active, coefficient_count
            )
            if support is None:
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
            return MultiBitRefinementResult(
              "unknown", None, (), tuple(conflicts), sat_iteration,
              coefficient_checks, len(lower_constraints),
              perf_counter() - started,
              "could not exactly reconstruct the refinement Farkas ray",
            )
          upper_rows, lower_rows = support
          inverse = {
            lifted: (original, label)
            for (original, label), lifted in witness_lifted.items()
          }
          raw_choices = tuple(sorted(inverse[row] for row in upper_rows))
          group_choices = {
            group_for_row[original]: label
            for original, label in raw_choices
          }
          choices = tuple(sorted(
            (representative[group], label)
            for group, label in group_choices.items()
          ))
          solver.add_clause(conflict_clause(choices))
          conflicts.append(MultiBitRefinementConflict(choices, lower_rows))
          if progress is not None:
            progress("refinement-conflict", {
              "elapsed": perf_counter() - started,
              "sat_iteration": sat_iteration,
              "coefficient_checks": coefficient_checks,
              "conflicts": len(conflicts),
              "choice_width": len(choices),
              "clause_width": len(choices) * free_bit_count,
              "lower_support": len(lower_rows),
              "active_trades": active_trades,
              "trade_clauses": trade_clauses,
              "symmetry_clauses": symmetry_clauses,
              "optimized_seed_distance": (
                -1 if optimized_distance is None else optimized_distance
              ),
            })
          break

        if model.Status not in (GRB.OPTIMAL, GRB.SUBOPTIMAL):
          return MultiBitRefinementResult(
            "unknown", None, (), tuple(conflicts), sat_iteration,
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
        for original, label in selected_labels.items():
          deficits[witness_lifted[original, label]] = 0
        violating = np.flatnonzero(deficits > 1e-7)
        if violating.size:
          ordered = violating[
            np.argsort(deficits[violating])[-cut_batch_size:]
          ]
          before = len(lower_constraints)
          for row in ordered:
            add_lower(int(row))
          if len(lower_constraints) == before:
            return MultiBitRefinementResult(
              "unknown", None, (), tuple(conflicts), sat_iteration,
              coefficient_checks, len(lower_constraints),
              perf_counter() - started, "separation stalled numerically",
            )
          model.update()
          continue

        integers = _integer_coefficients(coefficients, max_denominator)
        free_columns = []
        for coordinate in range(free_bit_count):
          column = [0] * (1 << input_count)
          for original, label in selected_labels.items():
            column[original] = (
              label >> (free_bit_count - 1 - coordinate)
            ) & 1
          free_columns.append(tuple(column))
        all_columns = scaffold + tuple(free_columns)
        encoding = FixedWitnessQubo(
          "sat", input_count, auxiliary_count, integers, all_columns,
          sat_iteration, len(lower_constraints), perf_counter() - started,
          "provisional",
        )
        valid, exact_message = verify_fixed_witness_qubo(
          predicate, encoding, care_mask=exposure_care
        )
        if valid:
          if subset_search:
            exact_message = (
              "exact exhaustive witness-subset exposure verification passed"
            )
          encoding = FixedWitnessQubo(
            "sat", input_count, auxiliary_count, integers, all_columns,
            sat_iteration, len(lower_constraints), perf_counter() - started,
            exact_message,
          )
          return MultiBitRefinementResult(
            "sat", encoding, tuple(free_columns), tuple(conflicts),
            sat_iteration, coefficient_checks, len(lower_constraints),
            perf_counter() - started,
            (
              "SAT chose the refinement and exact witness-subset exposure "
              "verification passed"
              if subset_search else
              "SAT chose the refinement and exact global verification passed"
            ),
          )

        recovery_limit = None
        if time_limit is not None:
          recovery_limit = max(
            0.01, time_limit - (perf_counter() - started)
          )
        recovered = synthesize_fixed_witness_qubo(
          predicate,
          input_count,
          all_columns,
          time_limit=recovery_limit,
          maximum_iterations=1000,
          cut_batch_size=cut_batch_size,
          max_denominator=max_denominator,
          care_mask=exposure_care,
        )
        if recovered.status == "sat":
          if subset_search:
            recovered = FixedWitnessQubo(
              recovered.status,
              recovered.input_count,
              recovered.auxiliary_count,
              recovered.coefficients,
              recovered.auxiliary_truth_columns,
              recovered.iterations,
              recovered.cuts,
              recovered.elapsed,
              "exact exhaustive witness-subset exposure verification passed",
            )
          return MultiBitRefinementResult(
            "sat", recovered, tuple(free_columns), tuple(conflicts),
            sat_iteration, coefficient_checks, len(lower_constraints),
            perf_counter() - started,
            (
              "SAT chose the refinement and L1 witness-subset exact "
              "recovery passed"
              if subset_search else
              "SAT chose the refinement and L1 exact recovery passed"
            ),
          )
        exact = _energy_vector(integers, lifted_bits)
        exact_bad = np.flatnonzero(
          (exact < 0) | (false_lifted & (exact < 1))
        )
        before = len(lower_constraints)
        for row in exact_bad[:cut_batch_size]:
          add_lower(int(row))
        if len(lower_constraints) == before:
          return MultiBitRefinementResult(
            "unknown", None, (), tuple(conflicts), sat_iteration,
            coefficient_checks, len(lower_constraints),
            perf_counter() - started,
            "exact reconstruction failed without a new separating row",
          )
        model.update()

    return MultiBitRefinementResult(
      "unknown", None, (), tuple(conflicts), completed_iterations,
      coefficient_checks, len(lower_constraints), perf_counter() - started,
      "multi-bit refinement search reached its bound",
    )
  finally:
    solver.delete()
    model.dispose()

"""Construct facet-exposed ideal QUBOs with SAT and Gaussian elimination.

This module is deliberately narrower than a general coefficient oracle.  SAT
chooses a set of lifted true rows that contains at least one row in every true
semantic fiber.  The chosen quadratic-moment rows are required to span a
hyperplane.  When they have rank ``D-1``, where

``D = 1 + q + choose(q, 2)``

for ``q`` lifted Boolean variables, exact rational Gaussian elimination
recovers the unique quadratic normal.  The normal is then exhaustively checked
for nonnegativity and exact separation.  No LP, MILP, or bounded coefficient
arithmetic is used.

Full-rank selections and rank-``D-1`` selections with an invalid normal yield
sound SAT clauses: at least one row of the independent basis cannot remain in
the zero face.  Lower-rank selections are enlarged lazily.  Consequently an
``ansatz-unsat`` result excludes every encoding whose complete lifted zero set
spans a facet, but it is not a general auxiliary lower bound: valid QUBOs may
expose lower-dimensional faces.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from math import gcd
from random import Random
from time import perf_counter
from typing import Callable, Sequence

from .atom_qubo import (
  _one_dimensional_integer_nullspace,
  evaluate_qubo,
  qubo_coefficient_count,
  qubo_features,
)

__all__ = [
  "GaussianFacetQuboEncoding",
  "synthesize_gaussian_facet_qubo",
  "synthesize_gaussian_witness_qubo",
  "verify_gaussian_facet_qubo",
]


def _predicate_table(
  predicate: Callable[..., bool] | Sequence[bool],
  input_count: int,
) -> tuple[bool, ...]:
  if callable(predicate):
    return tuple(
      bool(predicate(*row)) for row in product((0, 1), repeat=input_count)
    )
  table = tuple(bool(value) for value in predicate)
  if len(table) != 1 << input_count:
    raise ValueError("truth table length must be 2**input_count")
  return table


def _primitive(values: Sequence[int]) -> tuple[int, ...]:
  divisor = 0
  for value in values:
    divisor = gcd(divisor, abs(int(value)))
  if not divisor:
    raise ValueError("the zero vector has no primitive normalization")
  return tuple(int(value) // divisor for value in values)


def _independent_row_indices(
  rows: Sequence[Sequence[int]],
  *,
  stop_at: int | None = None,
) -> tuple[int, ...]:
  """Return source indices of an exact rational row basis.

  Rows are reduced only against earlier normalized pivot rows.  This is enough
  to test independence and preserves one source row for every pivot.
  """

  if not rows:
    return ()
  column_count = len(rows[0])
  basis: list[tuple[int, list[Fraction], int]] = []
  for source_index, source in enumerate(rows):
    if len(source) != column_count:
      raise ValueError("ragged matrix")
    row = [Fraction(value) for value in source]
    for pivot, pivot_row, _ in basis:
      if not row[pivot]:
        continue
      multiplier = row[pivot]
      row = [
        value - multiplier * pivot_value
        for value, pivot_value in zip(row, pivot_row)
      ]
    pivot = next((index for index, value in enumerate(row) if value), None)
    if pivot is None:
      continue
    scale = row[pivot]
    row = [value / scale for value in row]
    basis.append((pivot, row, source_index))
    if stop_at is not None and len(basis) >= stop_at:
      break
  return tuple(source for _, _, source in basis)


@dataclass(frozen=True)
class GaussianFacetQuboEncoding:
  """Result of :func:`synthesize_gaussian_facet_qubo`."""

  status: str
  input_count: int
  auxiliary_count: int
  coefficients: tuple[int, ...] | None
  auxiliary_truth_columns: tuple[tuple[int, ...], ...]
  iterations: int
  rank: int
  rank_clauses: int
  sign_clauses: int
  growth_clauses: int
  message: str


def _make_solver(name: str):
  try:
    from pysat.solvers import Solver
  except ImportError as error:  # pragma: no cover - environment dependent
    raise RuntimeError(
      "python-sat is required; install CryptoQUBO with the 'sat' extra"
    ) from error
  candidates = [name]
  if name == "cadical":
    candidates = ["cadical195", "cadical153", "cadical103"]
  last_error: Exception | None = None
  for candidate in candidates:
    try:
      return Solver(name=candidate), candidate
    except Exception as error:  # pragma: no cover - backend dependent
      last_error = error
  raise RuntimeError(f"no requested SAT backend is available: {candidates}") \
    from last_error


def _verify_coefficients(
  table: Sequence[bool],
  input_count: int,
  auxiliary_count: int,
  coefficients: Sequence[int],
) -> tuple[bool, tuple[tuple[int, ...], ...]]:
  auxiliary_rows = tuple(product((0, 1), repeat=auxiliary_count))
  chosen_labels: list[tuple[int, ...]] = []
  for original_index, original in enumerate(product((0, 1), repeat=input_count)):
    energies = tuple(
      evaluate_qubo(coefficients, original + auxiliary)
      for auxiliary in auxiliary_rows
    )
    if min(energies) < 0:
      return False, ()
    zero_labels = tuple(
      auxiliary for auxiliary, energy in zip(auxiliary_rows, energies)
      if energy == 0
    )
    if table[original_index] != bool(zero_labels):
      return False, ()
    chosen_labels.append(zero_labels[0] if zero_labels else (0,) * auxiliary_count)
  columns = tuple(
    tuple(label[index] for label in chosen_labels)
    for index in range(auxiliary_count)
  )
  return True, columns


def verify_gaussian_facet_qubo(
  predicate: Callable[..., bool] | Sequence[bool],
  encoding: GaussianFacetQuboEncoding,
) -> tuple[bool, str]:
  """Exhaustively verify a returned Gaussian-facet construction."""

  if encoding.status != "sat" or encoding.coefficients is None:
    return False, "the result does not contain a construction"
  table = _predicate_table(predicate, encoding.input_count)
  expected = qubo_coefficient_count(
    encoding.input_count + encoding.auxiliary_count
  )
  if len(encoding.coefficients) != expected:
    return False, f"expected {expected} coefficients"
  valid, columns = _verify_coefficients(
    table,
    encoding.input_count,
    encoding.auxiliary_count,
    encoding.coefficients,
  )
  if not valid:
    return False, "the QUBO is negative or has the wrong projected zero set"
  if columns != encoding.auxiliary_truth_columns:
    return False, "reported auxiliary columns are not the canonical witnesses"
  return True, "exact exhaustive verification passed"


def synthesize_gaussian_facet_qubo(
  predicate: Callable[..., bool] | Sequence[bool],
  input_count: int,
  auxiliary_count: int = 0,
  *,
  sat_solver: str = "cadical",
  maximum_iterations: int | None = None,
  time_limit: float | None = None,
  prefer_sparse_zero_face: bool = True,
  seed_auxiliary_colors: Sequence[int] | None = None,
  progress: Callable[[str, dict[str, int | float | str]], None] | None = None,
) -> GaussianFacetQuboEncoding:
  """Search the full-facet ansatz using only SAT and exact Gaussian algebra.

  SAT variables indicate which lifted rows of true semantic fibers lie in the
  proposed zero face.  At least one label is selected in every true fiber.
  Auxiliary-coordinate complementation fixes label zero in the first true
  fiber without loss of generality.
  """

  if input_count < 0 or auxiliary_count < 0:
    raise ValueError("input and auxiliary counts must be nonnegative")
  if maximum_iterations is not None and maximum_iterations < 1:
    raise ValueError("maximum_iterations must be positive")
  if time_limit is not None and time_limit <= 0:
    raise ValueError("time_limit must be positive")
  table = _predicate_table(predicate, input_count)
  variable_count = input_count + auxiliary_count
  coefficient_count = qubo_coefficient_count(variable_count)
  started = perf_counter()

  def emit(stage: str, **statistics: int | float | str) -> None:
    if progress is not None:
      progress(stage, {"elapsed": perf_counter() - started, **statistics})

  if not any(table):
    coefficients = (1,) + (0,) * (coefficient_count - 1)
    return GaussianFacetQuboEncoding(
      "sat", input_count, auxiliary_count, coefficients,
      tuple(() for _ in range(auxiliary_count)), 0, 0, 0, 0, 0,
      "constant-one QUBO for an empty relation",
    )
  if all(table):
    coefficients = (0,) * coefficient_count
    columns = tuple((0,) * (1 << input_count) for _ in range(auxiliary_count))
    return GaussianFacetQuboEncoding(
      "sat", input_count, auxiliary_count, coefficients, columns,
      0, 0, 0, 0, 0, "zero QUBO for the universal relation",
    )
  if seed_auxiliary_colors is not None:
    if len(seed_auxiliary_colors) != 1 << input_count:
      raise ValueError("seed colors must have 2**input_count entries")
    if any(
      color < 0 or color >= 1 << auxiliary_count
      for color, is_true in zip(seed_auxiliary_colors, table) if is_true
    ):
      raise ValueError("a true-row seed color is outside the auxiliary cube")

  lifted_rows: list[tuple[int, int, tuple[int, ...]]] = []
  fiber_variables: dict[int, list[int]] = {}
  variable_to_row: dict[int, tuple[int, int, tuple[int, ...]]] = {}
  next_variable = 1
  for original_index, is_true in enumerate(table):
    if not is_true:
      continue
    fiber = []
    original = tuple(
      (original_index >> (input_count - 1 - index)) & 1
      for index in range(input_count)
    )
    for auxiliary_index, auxiliary in enumerate(
      product((0, 1), repeat=auxiliary_count)
    ):
      item = (original_index, auxiliary_index, qubo_features(original + auxiliary))
      lifted_rows.append(item)
      variable_to_row[next_variable] = item
      fiber.append(next_variable)
      next_variable += 1
    fiber_variables[original_index] = fiber

  if len(lifted_rows) < coefficient_count - 1:
    return GaussianFacetQuboEncoding(
      "ansatz-unsat", input_count, auxiliary_count, None, (), 0,
      len(lifted_rows), 0, 0, 0,
      "too few lifted true rows to span a quadratic facet",
    )

  solver, actual_solver = _make_solver(sat_solver)
  rank_clauses = 0
  sign_clauses = 0
  growth_clauses = 0
  last_rank = 0
  try:
    for fiber in fiber_variables.values():
      solver.add_clause(fiber)
    first_true = next(index for index, value in enumerate(table) if value)
    # Complement each auxiliary coordinate so one zero witness in the first
    # true fiber is the all-zero label.  This removes 2**m equivalent faces.
    solver.add_clause([fiber_variables[first_true][0]])
    # Most parsimonious ideal encodings have one or only a few zero labels per
    # true semantic fiber.  Negative phases therefore start near a witness
    # transversal instead of selecting almost the complete lifted true cube.
    # Dense phases remain useful as an explicit diagnostic option.
    if seed_auxiliary_colors is None:
      phase_sign = -1 if prefer_sparse_zero_face else 1
      phases = [phase_sign * variable for variable in variable_to_row]
    else:
      phases = []
      for variable, (original_index, auxiliary_index, _) in variable_to_row.items():
        color = int(seed_auxiliary_colors[original_index])
        auxiliary = tuple(
          (color >> coordinate) & 1
          for coordinate in range(auxiliary_count)
        )
        seeded_index = sum(
          bit << (auxiliary_count - 1 - coordinate)
          for coordinate, bit in enumerate(auxiliary)
        )
        phases.append(variable if auxiliary_index == seeded_index else -variable)
    solver.set_phases(phases)

    iterations = 0
    while maximum_iterations is None or iterations < maximum_iterations:
      if time_limit is not None and perf_counter() - started >= time_limit:
        return GaussianFacetQuboEncoding(
          "unknown", input_count, auxiliary_count, None, (), iterations,
          last_rank, rank_clauses, sign_clauses, growth_clauses,
          f"{actual_solver} Gaussian-facet search reached its time limit",
        )
      iterations += 1
      if not solver.solve():
        return GaussianFacetQuboEncoding(
          "ansatz-unsat", input_count, auxiliary_count, None, (), iterations,
          last_rank, rank_clauses, sign_clauses, growth_clauses,
          f"{actual_solver} excluded every full-facet zero selection",
        )
      model = {literal for literal in solver.get_model() if literal > 0}
      selected_variables = tuple(
        variable for variable in variable_to_row if variable in model
      )
      selected_features = tuple(
        variable_to_row[variable][2] for variable in selected_variables
      )
      basis_positions = _independent_row_indices(
        selected_features, stop_at=coefficient_count
      )
      last_rank = len(basis_positions)
      emit(
        "gaussian-iteration",
        iteration=iterations,
        selected_rows=len(selected_variables),
        rank=last_rank,
        rank_clauses=rank_clauses,
        sign_clauses=sign_clauses,
        growth_clauses=growth_clauses,
      )

      if last_rank >= coefficient_count:
        clause = [
          -selected_variables[position] for position in basis_positions
        ]
        solver.add_clause(clause)
        rank_clauses += 1
        continue

      if last_rank < coefficient_count - 1:
        unselected = [
          variable for variable in variable_to_row if variable not in model
        ]
        if not unselected:
          return GaussianFacetQuboEncoding(
            "ansatz-unsat", input_count, auxiliary_count, None, (), iterations,
            last_rank, rank_clauses, sign_clauses, growth_clauses,
            "all true lifted rows span less than a facet",
          )
        # Any rank-(D-1) set must contain a row outside this lower-rank set.
        solver.add_clause(unselected)
        growth_clauses += 1
        continue

      basis_variables = tuple(
        selected_variables[position] for position in basis_positions
      )
      normal = _one_dimensional_integer_nullspace([
        variable_to_row[variable][2] for variable in basis_variables
      ])
      if normal is None:
        raise AssertionError("rank D-1 basis did not have nullity one")
      normal = _primitive(normal)
      for candidate in (normal, tuple(-value for value in normal)):
        valid, columns = _verify_coefficients(
          table, input_count, auxiliary_count, candidate
        )
        if not valid:
          continue
        result = GaussianFacetQuboEncoding(
          "sat", input_count, auxiliary_count, candidate, columns, iterations,
          last_rank, rank_clauses, sign_clauses, growth_clauses,
          f"constructed with {actual_solver} and exact Gaussian elimination",
        )
        verified, message = verify_gaussian_facet_qubo(predicate, result)
        if not verified:
          raise AssertionError(f"internal Gaussian-QUBO verification failed: {message}")
        return result

      # These D-1 rows determine the unique normal up to scale, and neither
      # orientation is a valid ideal QUBO.  No valid facet may contain them all.
      solver.add_clause([-variable for variable in basis_variables])
      sign_clauses += 1

    return GaussianFacetQuboEncoding(
      "unknown", input_count, auxiliary_count, None, (), iterations,
      last_rank, rank_clauses, sign_clauses, growth_clauses,
      "maximum Gaussian-facet iterations reached",
    )
  finally:
    solver.delete()


def synthesize_gaussian_witness_qubo(
  predicate: Callable[..., bool] | Sequence[bool],
  input_count: int,
  auxiliary_count: int,
  *,
  sat_solver: str = "cadical195",
  maximum_iterations: int | None = None,
  time_limit: float | None = None,
  seed_auxiliary_colors: Sequence[int] | None = None,
  force_seed_first: bool = False,
  basis_clause_batch: int = 16,
  progress: Callable[[str, dict[str, int | float | str]], None] | None = None,
) -> GaussianFacetQuboEncoding:
  """Search rank-``D-1`` witness transversals with octahedral SAT clauses.

  Unlike :func:`synthesize_gaussian_facet_qubo`, this master stores exactly one
  auxiliary label per true semantic row.  Every four-row octahedral syndrome
  obstruction is compiled before search.  A candidate whose selected moment
  rows have rank ``D-1`` determines its QUBO by Gaussian elimination; full-rank
  bases and wrong-sign normals become exact Boolean blocking clauses.

  The method is complete only for encodings admitting a rank-``D-1`` witness
  transversal.  That restriction is explicit in ``ansatz-unsat`` results.
  """

  if input_count < 0 or auxiliary_count < 0:
    raise ValueError("input and auxiliary counts must be nonnegative")
  if basis_clause_batch < 1:
    raise ValueError("basis_clause_batch must be positive")
  table = _predicate_table(predicate, input_count)
  variable_count = input_count + auxiliary_count
  coefficient_count = qubo_coefficient_count(variable_count)
  started = perf_counter()

  def emit(stage: str, **statistics: int | float | str) -> None:
    if progress is not None:
      progress(stage, {"elapsed": perf_counter() - started, **statistics})

  if not any(table) or all(table):
    return synthesize_gaussian_facet_qubo(
      table, input_count, auxiliary_count,
      maximum_iterations=1, time_limit=time_limit,
    )
  true_rows = tuple(index for index, value in enumerate(table) if value)
  if len(true_rows) < coefficient_count - 1:
    return GaussianFacetQuboEncoding(
      "ansatz-unsat", input_count, auxiliary_count, None, (), 0,
      len(true_rows), 0, 0, 0,
      "too few semantic true rows for a rank-D-1 witness transversal",
    )
  if seed_auxiliary_colors is not None:
    if len(seed_auxiliary_colors) != 1 << input_count:
      raise ValueError("seed colors must have 2**input_count entries")
    if any(
      color < 0 or color >= 1 << auxiliary_count
      for color, is_true in zip(seed_auxiliary_colors, table) if is_true
    ):
      raise ValueError("a true-row seed color is outside the auxiliary cube")

  if auxiliary_count == 0:
    features = [
      qubo_features(tuple(
        (row >> (input_count - 1 - index)) & 1
        for index in range(input_count)
      ))
      for row in true_rows
    ]
    basis = _independent_row_indices(features, stop_at=coefficient_count)
    if len(basis) != coefficient_count - 1:
      return GaussianFacetQuboEncoding(
        "ansatz-unsat", input_count, auxiliary_count, None, (), 1,
        len(basis), int(len(basis) == coefficient_count), 0, 0,
        "the fixed zero-auxiliary witness does not span one facet",
      )
    normal = _one_dimensional_integer_nullspace([features[index] for index in basis])
    assert normal is not None
    for candidate in (normal, tuple(-value for value in normal)):
      valid, columns = _verify_coefficients(
        table, input_count, auxiliary_count, candidate
      )
      if valid:
        return GaussianFacetQuboEncoding(
          "sat", input_count, auxiliary_count, _primitive(candidate), columns,
          1, len(basis), 0, 0, 0, "recovered by exact Gaussian elimination",
        )
    return GaussianFacetQuboEncoding(
      "ansatz-unsat", input_count, auxiliary_count, None, (), 1,
      len(basis), 0, 1, 0, "the unique witness normal has no valid orientation",
    )

  try:
    from .trade_qubo import octahedral_trade_hyperedges
  except ImportError as error:  # pragma: no cover
    raise RuntimeError("the octahedral trade module is required") from error
  hyperedges = octahedral_trade_hyperedges(table, input_count)
  variables = {
    (row, coordinate): 1 + index * auxiliary_count + coordinate
    for index, row in enumerate(true_rows)
    for coordinate in range(auxiliary_count)
  }
  next_variable = 1 + len(variables)
  solver, actual_solver = _make_solver(sat_solver)
  rank_clauses = 0
  sign_clauses = 0
  growth_clauses = 0
  last_rank = 0

  def label_change_clause(rows: Sequence[int], colors: dict[int, int]) -> list[int]:
    clause: list[int] = []
    for row in rows:
      color = colors[row]
      for coordinate in range(auxiliary_count):
        variable = variables[row, coordinate]
        clause.append(-variable if (color >> coordinate) & 1 else variable)
    return clause

  def add_xor2(output: int, first: int, second: int) -> None:
    solver.add_clause([-first, -second, -output])
    solver.add_clause([first, second, -output])
    solver.add_clause([first, -second, output])
    solver.add_clause([-first, second, output])

  try:
    for coordinate in range(auxiliary_count):
      solver.add_clause([-variables[true_rows[0], coordinate]])
    for edge in hyperedges:
      parity = []
      for coordinate in range(auxiliary_count):
        first_xor, second_xor, output = (
          next_variable, next_variable + 1, next_variable + 2
        )
        next_variable += 3
        add_xor2(
          first_xor,
          variables[edge[0], coordinate],
          variables[edge[1], coordinate],
        )
        add_xor2(
          second_xor, first_xor, variables[edge[2], coordinate]
        )
        add_xor2(output, second_xor, variables[edge[3], coordinate])
        parity.append(output)
      solver.add_clause(parity)
    phases = []
    for row in true_rows:
      color = 0 if seed_auxiliary_colors is None else int(seed_auxiliary_colors[row])
      for coordinate in range(auxiliary_count):
        variable = variables[row, coordinate]
        phases.append(variable if (color >> coordinate) & 1 else -variable)
    solver.set_phases(phases)

    iterations = 0
    while maximum_iterations is None or iterations < maximum_iterations:
      if time_limit is not None and perf_counter() - started >= time_limit:
        return GaussianFacetQuboEncoding(
          "unknown", input_count, auxiliary_count, None, (), iterations,
          last_rank, rank_clauses, sign_clauses, growth_clauses,
          f"{actual_solver} witness search reached its time limit",
        )
      iterations += 1
      assumptions = phases if force_seed_first and iterations == 1 else ()
      if not solver.solve(assumptions=assumptions):
        return GaussianFacetQuboEncoding(
          "ansatz-unsat", input_count, auxiliary_count, None, (), iterations,
          last_rank, rank_clauses, sign_clauses, growth_clauses,
          f"{actual_solver} excluded every rank-D-1 trade coloring",
        )
      model = {literal for literal in solver.get_model() if literal > 0}
      colors = {
        row: sum(
          1 << coordinate
          for coordinate in range(auxiliary_count)
          if variables[row, coordinate] in model
        )
        for row in true_rows
      }
      features = []
      for row in true_rows:
        original = tuple(
          (row >> (input_count - 1 - index)) & 1
          for index in range(input_count)
        )
        auxiliary = tuple(
          (colors[row] >> coordinate) & 1
          for coordinate in range(auxiliary_count)
        )
        features.append(qubo_features(original + auxiliary))
      basis = _independent_row_indices(features, stop_at=coefficient_count)
      last_rank = len(basis)
      emit(
        "witness-iteration", iteration=iterations,
        rank=last_rank, hyperedges=len(hyperedges),
        rank_clauses=rank_clauses, sign_clauses=sign_clauses,
        growth_clauses=growth_clauses,
      )
      if last_rank >= coefficient_count:
        bases = {tuple(sorted(basis))}
        random = Random(iterations)
        attempts = 0
        while len(bases) < basis_clause_batch and attempts < 4 * basis_clause_batch:
          attempts += 1
          order = list(range(len(features)))
          random.shuffle(order)
          shuffled_basis = _independent_row_indices(
            [features[index] for index in order], stop_at=coefficient_count
          )
          if len(shuffled_basis) != coefficient_count:
            continue
          bases.add(tuple(sorted(order[index] for index in shuffled_basis)))
        for full_basis in bases:
          solver.add_clause(label_change_clause(
            [true_rows[index] for index in full_basis], colors
          ))
        rank_clauses += len(bases)
        continue
      if last_rank < coefficient_count - 1:
        # This exact coloring cannot satisfy the rank-D-1 witness ansatz.
        solver.add_clause(label_change_clause(true_rows, colors))
        growth_clauses += 1
        continue
      normal = _one_dimensional_integer_nullspace([
        features[index] for index in basis
      ])
      assert normal is not None
      for candidate in (normal, tuple(-value for value in normal)):
        valid, columns = _verify_coefficients(
          table, input_count, auxiliary_count, candidate
        )
        if valid:
          result = GaussianFacetQuboEncoding(
            "sat", input_count, auxiliary_count, _primitive(candidate), columns,
            iterations, last_rank, rank_clauses, sign_clauses, growth_clauses,
            f"constructed with {actual_solver}, octahedra, and Gaussian elimination",
          )
          if not verify_gaussian_facet_qubo(predicate, result)[0]:
            raise AssertionError("Gaussian witness construction failed verification")
          return result
      solver.add_clause(label_change_clause(
        [true_rows[index] for index in basis], colors
      ))
      sign_clauses += 1

    return GaussianFacetQuboEncoding(
      "unknown", input_count, auxiliary_count, None, (), iterations,
      last_rank, rank_clauses, sign_clauses, growth_clauses,
      "maximum Gaussian witness iterations reached",
    )
  finally:
    solver.delete()

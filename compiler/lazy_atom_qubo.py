"""Memory-compact, lazy SAT synthesis from certified QUBO atoms.

The original atom engine stores a full ``O(q**2)`` coefficient vector and a
``2**q`` positive-row mask for every atom.  That is excellent at small widths
but makes a 12--16 input compiler impossible.  This module keeps a local atom
as only

``(support, local coefficients, local positive mask)``

and lifts coefficients only for the atoms in a final construction.
Compatibility with the selected auxiliary witnesses and coverage of false
lifted rows are both separated lazily.  Every SAT result is still an exact sum
of globally nonnegative integer quadratics; catalogue UNSAT beyond four total
lifted variables remains explicitly relative to the selected atom families.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations, product
from math import comb
from time import perf_counter
from typing import Callable, Iterable, Sequence

from .atom_qubo import (
  AtomQuboEncoding,
  NonnegativeQuboAtom,
  _consecutive_product_coefficients,
  _lift_local_coefficients,
  _pair_position,
  _predicate_table,
  _primitive_vector,
  evaluate_qubo,
  local_boolean_quadratic_facets,
  qubo_coefficient_count,
  single_false_row_consecutive_product_atom,
  validate_nonnegative_atom,
  verify_atom_qubo_encoding,
)

__all__ = [
  "CompactNonnegativeQuboAtom",
  "compact_atom_from_global",
  "compact_atom_from_standard_qubo",
  "compact_lifted_local_facet_catalog",
  "compact_relation_consecutive_product_atoms",
  "standard_qubo_to_atom_order",
  "synthesize_lazy_atom_qubo",
]


def _local_row(values: Sequence[int | bool], support: Sequence[int]) -> int:
  result = 0
  for index in support:
    result = (result << 1) | int(values[index])
  return result


def _row_index_projection(
  row_index: int,
  variable_count: int,
  support: Sequence[int],
) -> int:
  result = 0
  for index in support:
    result = (
      result << 1
    ) | ((row_index >> (variable_count - 1 - index)) & 1)
  return result


@dataclass(frozen=True)
class CompactNonnegativeQuboAtom:
  """A certified atom represented only on the coordinates it touches."""

  variable_count: int
  support: tuple[int, ...]
  local_coefficients: tuple[int, ...]
  positive_local_mask: int
  source: str = "compact-custom"

  def is_positive_index(self, row_index: int) -> bool:
    local = _row_index_projection(row_index, self.variable_count, self.support)
    return bool((self.positive_local_mask >> local) & 1)

  def energy(self, values: Sequence[int | bool]) -> int:
    local_values = tuple(int(values[index]) for index in self.support)
    return evaluate_qubo(self.local_coefficients, local_values)

  def lift_coefficients(self) -> tuple[int, ...]:
    return _lift_local_coefficients(
      self.local_coefficients, self.support, self.variable_count
    )


def _compact_from_local(
  variable_count: int,
  support: Sequence[int],
  local_coefficients: Sequence[int],
  source: str,
) -> CompactNonnegativeQuboAtom:
  support = tuple(support)
  local = tuple(int(value) for value in local_coefficients)
  if len(local) != qubo_coefficient_count(len(support)):
    raise ValueError("local coefficient count does not match support")
  active = set(
    index for index in range(len(support)) if local[1 + index] != 0
  )
  position = 1 + len(support)
  for first in range(len(support)):
    for second in range(first + 1, len(support)):
      if local[position] != 0:
        active.add(first)
        active.add(second)
      position += 1
  if len(active) != len(support):
    active = tuple(sorted(active))
    reduced = [local[0]]
    reduced.extend(local[1 + index] for index in active)
    for first in range(len(active)):
      for second in range(first + 1, len(active)):
        reduced.append(local[
          _pair_position(len(support), active[first], active[second])
        ])
    support = tuple(support[index] for index in active)
    local = tuple(reduced)
  local = _primitive_vector(local)
  positive_mask = 0
  maximum = 0
  for row_index, row in enumerate(product((0, 1), repeat=len(support))):
    energy = evaluate_qubo(local, row)
    if energy < 0:
      raise ValueError("a compact atom must be nonnegative on its local cube")
    if energy:
      positive_mask |= 1 << row_index
      maximum = max(maximum, energy)
  if maximum == 0:
    raise ValueError("the zero polynomial is not an atom")
  return CompactNonnegativeQuboAtom(
    variable_count, support, local, positive_mask, source
  )


def compact_atom_from_global(
  atom: Sequence[int] | NonnegativeQuboAtom,
  *,
  source: str = "compact-global",
) -> CompactNonnegativeQuboAtom:
  """Validate a global atom and project it onto its actual support."""

  validated = (
    validate_nonnegative_atom(atom.coefficients, source=atom.source)
    if isinstance(atom, NonnegativeQuboAtom)
    else validate_nonnegative_atom(atom, source=source)
  )
  variable_count = validated.variable_count
  support = validated.support
  global_coefficients = validated.coefficients
  local = [global_coefficients[0]]
  local.extend(global_coefficients[1 + index] for index in support)
  for first in range(len(support)):
    for second in range(first + 1, len(support)):
      local.append(global_coefficients[_pair_position(
        variable_count, support[first], support[second]
      )])
  return _compact_from_local(
    variable_count, support, local, validated.source
  )


def standard_qubo_to_atom_order(
  coefficients: Sequence[int],
  input_count: int,
  auxiliary_count: int,
) -> tuple[int, ...]:
  """Convert CryptoQUBO's legacy coefficient order to constant-first order.

  The legacy order is original linear, original pairs, original/auxiliary
  pairs grouped by auxiliary, auxiliary linear, auxiliary pairs, constant.
  The compact engine uses constant, every linear term, then lexicographic
  pairs on the combined variable vector.
  """

  variable_count = input_count + auxiliary_count
  expected = qubo_coefficient_count(variable_count)
  if len(coefficients) != expected:
    raise ValueError(f"expected {expected} coefficients")
  source = tuple(int(value) for value in coefficients)
  result = [0] * expected
  position = 0
  for index in range(input_count):
    result[1 + index] = source[position]
    position += 1
  for first in range(input_count):
    for second in range(first + 1, input_count):
      result[_pair_position(variable_count, first, second)] = source[position]
      position += 1
  for auxiliary in range(auxiliary_count):
    for original in range(input_count):
      result[_pair_position(
        variable_count, original, input_count + auxiliary
      )] = source[position]
      position += 1
  for auxiliary in range(auxiliary_count):
    result[1 + input_count + auxiliary] = source[position]
    position += 1
  for first in range(auxiliary_count):
    for second in range(first + 1, auxiliary_count):
      result[_pair_position(
        variable_count, input_count + first, input_count + second
      )] = source[position]
      position += 1
  result[0] = source[position]
  position += 1
  if position != expected:
    raise AssertionError("legacy coefficient conversion did not consume input")
  return tuple(result)


def compact_atom_from_standard_qubo(
  coefficients: Sequence[int],
  input_count: int,
  auxiliary_count: int,
  *,
  source: str = "certified-global-potential",
) -> CompactNonnegativeQuboAtom:
  """Import and certify an existing global/telescoping QUBO as one atom."""

  return compact_atom_from_global(
    standard_qubo_to_atom_order(
      coefficients, input_count, auxiliary_count
    ),
    source=source,
  )


def compact_lifted_local_facet_catalog(
  variable_count: int,
  max_local_arity: int = 4,
) -> tuple[CompactNonnegativeQuboAtom, ...]:
  """Lift local facets without allocating global coefficient vectors."""

  max_local_arity = min(max_local_arity, variable_count, 4)
  atoms: dict[
    tuple[tuple[int, ...], tuple[int, ...]], CompactNonnegativeQuboAtom
  ] = {}
  for arity in range(1, max_local_arity + 1):
    for support in combinations(range(variable_count), arity):
      for local in local_boolean_quadratic_facets(arity):
        atom = _compact_from_local(
          variable_count,
          support,
          local,
          f"compact-exact-local-facet-{arity}",
        )
        atoms.setdefault((atom.support, atom.local_coefficients), atom)
  return tuple(atoms.values())


def compact_relation_consecutive_product_atoms(
  predicate: Callable[..., bool] | Sequence[bool],
  input_count: int,
  auxiliary_count: int,
  max_support: int = 5,
) -> tuple[CompactNonnegativeQuboAtom, ...]:
  """Generate relation-compatible ``L(L-1)`` atoms compactly."""

  table = _predicate_table(predicate, input_count)
  variable_count = input_count + auxiliary_count
  max_support = min(max_support, variable_count)
  if max_support < 1:
    return ()
  original_rows = tuple(product((0, 1), repeat=input_count))
  true_rows = tuple(
    original_rows[index] for index, value in enumerate(table) if value
  )
  if not true_rows:
    return ()
  auxiliary_rows = tuple(product((0, 1), repeat=auxiliary_count))
  atoms: dict[
    tuple[tuple[int, ...], tuple[int, ...]], CompactNonnegativeQuboAtom
  ] = {}
  for support_size in range(1, max_support + 1):
    for support in combinations(range(variable_count), support_size):
      for trailing_signs in product((-1, 1), repeat=support_size - 1):
        weights = (1,) + trailing_signs
        original_terms = tuple(
          (index, weight)
          for index, weight in zip(support, weights)
          if index < input_count
        )
        auxiliary_terms = tuple(
          (index - input_count, weight)
          for index, weight in zip(support, weights)
          if index >= input_count
        )
        auxiliary_sums = {
          sum(weight * auxiliary[index] for index, weight in auxiliary_terms)
          for auxiliary in auxiliary_rows
        }
        allowed_constants: set[int] | None = None
        for original in true_rows:
          original_sum = sum(
            weight * original[index] for index, weight in original_terms
          )
          row_constants = {
            constant
            for auxiliary_sum in auxiliary_sums
            for value in (original_sum + auxiliary_sum,)
            for constant in (-value, 1 - value)
          }
          allowed_constants = (
            row_constants
            if allowed_constants is None
            else allowed_constants & row_constants
          )
          if not allowed_constants:
            break
        if not allowed_constants:
          continue
        for constant in allowed_constants:
          # The coefficient helper is used on a local cube, so it never
          # allocates the full lifted coefficient vector.
          local = _consecutive_product_coefficients(
            support_size,
            tuple(range(support_size)),
            weights,
            constant,
          )
          if local is None:
            continue
          compact = _compact_from_local(
            variable_count,
            support,
            local,
            f"compact-relation-consecutive-product-{support_size}",
          )
          atoms.setdefault((compact.support, compact.local_coefficients), compact)
  return tuple(atoms.values())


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


def _atom_has_zero_in_true_fiber(
  atom: CompactNonnegativeQuboAtom,
  original_index: int,
  input_count: int,
  auxiliary_count: int,
) -> bool:
  for auxiliary_index in range(1 << auxiliary_count):
    row_index = (original_index << auxiliary_count) | auxiliary_index
    if not atom.is_positive_index(row_index):
      return True
  return False


def synthesize_lazy_atom_qubo(
  predicate: Callable[..., bool] | Sequence[bool],
  input_count: int,
  auxiliary_count: int = 0,
  *,
  max_local_arity: int = 4,
  max_consecutive_product_support: int = 5,
  extra_atoms: Iterable[
    Sequence[int] | NonnegativeQuboAtom | CompactNonnegativeQuboAtom
  ] = (),
  known_auxiliary_truth_columns: Sequence[Sequence[int | bool]] | None = None,
  sat_solver: str = "cadical",
  coverage_batch_size: int = 64,
  maximum_iterations: int | None = None,
  time_limit: float | None = None,
  eager_compatibility_limit: int = 20_000_000,
  max_eager_hypermetric_checks: int = 5_000_000,
  progress: Callable[[str, dict[str, int | float | str]], None] | None = None,
) -> AtomQuboEncoding:
  """Construct an exact atom QUBO with a compact lazy SAT master."""

  if input_count < 0 or auxiliary_count < 0:
    raise ValueError("input and auxiliary counts must be nonnegative")
  if coverage_batch_size < 1:
    raise ValueError("coverage_batch_size must be positive")
  table = _predicate_table(predicate, input_count)
  variable_count = input_count + auxiliary_count
  started = perf_counter()

  def emit(stage: str, **statistics: int | float | str) -> None:
    if progress is not None:
      progress(stage, {"elapsed": perf_counter() - started, **statistics})

  if not any(table):
    coefficients = (1,) + (0,) * (
      qubo_coefficient_count(variable_count) - 1
    )
    return AtomQuboEncoding(
      "sat", input_count, auxiliary_count, coefficients,
      tuple(() for _ in range(auxiliary_count)), (), 0, True, 0, 0,
      "constant-one QUBO for an empty relation",
    )
  if all(table):
    coefficients = (0,) * qubo_coefficient_count(variable_count)
    columns = tuple((0,) * (1 << input_count) for _ in range(auxiliary_count))
    return AtomQuboEncoding(
      "sat", input_count, auxiliary_count, coefficients, columns,
      (), 0, True, 0, 0, "zero QUBO for the universal relation",
    )

  atom_map: dict[
    tuple[tuple[int, ...], tuple[int, ...]], CompactNonnegativeQuboAtom
  ] = {}
  for atom in compact_lifted_local_facet_catalog(
    variable_count, max_local_arity
  ):
    atom_map.setdefault((atom.support, atom.local_coefficients), atom)
  requested_hypermetric_support = max_consecutive_product_support
  true_count = sum(table)
  while max_consecutive_product_support > 0:
    candidate_count = sum(
      comb(variable_count, support_size) * (1 << (support_size - 1))
      for support_size in range(1, max_consecutive_product_support + 1)
    )
    if candidate_count * true_count <= max_eager_hypermetric_checks:
      break
    max_consecutive_product_support -= 1
  if max_consecutive_product_support != requested_hypermetric_support:
    emit(
      "compact-hypermetric-cap",
      requested_support=requested_hypermetric_support,
      effective_support=max_consecutive_product_support,
    )
  if max_consecutive_product_support:
    for atom in compact_relation_consecutive_product_atoms(
      table,
      input_count,
      auxiliary_count,
      max_consecutive_product_support,
    ):
      atom_map.setdefault((atom.support, atom.local_coefficients), atom)
  single_false = single_false_row_consecutive_product_atom(
    table, input_count, auxiliary_count
  )
  if single_false is not None:
    atom = compact_atom_from_global(single_false)
    atom_map.setdefault((atom.support, atom.local_coefficients), atom)
  for extra in extra_atoms:
    atom = (
      extra
      if isinstance(extra, CompactNonnegativeQuboAtom)
      else compact_atom_from_global(extra)
    )
    if atom.variable_count != variable_count:
      raise ValueError("an extra atom has the wrong variable count")
    atom_map.setdefault((atom.support, atom.local_coefficients), atom)
  atoms = tuple(atom_map.values())
  emit("compact-catalog", atoms=len(atoms))
  catalog_complete = variable_count <= 4 and max_local_arity >= variable_count
  if not atoms:
    return AtomQuboEncoding(
      "catalog-unsat", input_count, auxiliary_count, None, (), (), 0,
      catalog_complete, 0, 0, "the compact atom catalogue is empty",
    )

  true_indices = tuple(index for index, value in enumerate(table) if value)
  estimated_checks = len(atoms) * len(true_indices) * (1 << auxiliary_count)
  eager_compatibility = estimated_checks <= eager_compatibility_limit
  if eager_compatibility:
    atoms = tuple(
      atom for atom in atoms
      if all(_atom_has_zero_in_true_fiber(
        atom, original_index, input_count, auxiliary_count
      ) for original_index in true_indices)
    )
    emit("compact-filter", usable_atoms=len(atoms))
    if not atoms:
      return AtomQuboEncoding(
        "catalog-unsat", input_count, auxiliary_count, None, (), (), 0,
        catalog_complete, 0, 0,
        "no compact atom has a zero label in every true fiber",
      )

  known_columns: tuple[tuple[int, ...], ...] | None = None
  if known_auxiliary_truth_columns is not None:
    known_columns = tuple(
      tuple(int(value) for value in column)
      for column in known_auxiliary_truth_columns
    )
    if len(known_columns) != auxiliary_count:
      raise ValueError("known auxiliary column count does not match width")
    if any(len(column) != 1 << input_count for column in known_columns):
      raise ValueError("known auxiliary columns must have 2**input_count rows")
    if any(value not in (0, 1) for column in known_columns for value in column):
      raise ValueError("known auxiliary columns must be Boolean")

  solver, actual_solver = _make_solver(sat_solver)
  compatibility_clauses = 0
  coverage_clauses = 0
  learned_compatibility: set[tuple[int, ...]] = set()
  try:
    next_variable = len(atoms) + 1
    auxiliary_variables: dict[tuple[int, int], int] = {}
    for original_index in true_indices:
      for coordinate in range(auxiliary_count):
        auxiliary_variables[original_index, coordinate] = next_variable
        next_variable += 1
    solver.add_clause(list(range(1, len(atoms) + 1)))
    phases = [-variable for variable in range(1, len(atoms) + 1)]
    phases.extend(-variable for variable in auxiliary_variables.values())
    solver.set_phases(phases)
    if known_columns is not None:
      for original_index in true_indices:
        for coordinate, column in enumerate(known_columns):
          variable = auxiliary_variables[original_index, coordinate]
          solver.add_clause([variable if column[original_index] else -variable])
    if eager_compatibility:
      for atom_index, atom in enumerate(atoms):
        atom_variable = atom_index + 1
        for original_index in true_indices:
          base = original_index << auxiliary_count
          for auxiliary_index in range(1 << auxiliary_count):
            if not atom.is_positive_index(base | auxiliary_index):
              continue
            clause = [-atom_variable]
            for coordinate in range(auxiliary_count):
              variable = auxiliary_variables[original_index, coordinate]
              bit = (
                auxiliary_index >> (auxiliary_count - 1 - coordinate)
              ) & 1
              clause.append(-variable if bit else variable)
            solver.add_clause(clause)
            compatibility_clauses += 1
    emit(
      "compact-cnf", variables=next_variable - 1,
      atoms=len(atoms), true_rows=len(true_indices),
    )

    positive_clause_cache: dict[int, tuple[int, ...]] = {}

    def positive_atom_clause(row_index: int) -> tuple[int, ...]:
      if row_index not in positive_clause_cache:
        positive_clause_cache[row_index] = tuple(
          index + 1 for index, atom in enumerate(atoms)
          if atom.is_positive_index(row_index)
        )
      return positive_clause_cache[row_index]

    iterations = 0
    while maximum_iterations is None or iterations < maximum_iterations:
      if time_limit is not None and perf_counter() - started >= time_limit:
        return AtomQuboEncoding(
          "unknown", input_count, auxiliary_count, None, (), (), len(atoms),
          catalog_complete, iterations, coverage_clauses,
          f"{actual_solver} compact atom search reached its time limit; "
          f"compatibility_clauses={compatibility_clauses}",
        )
      iterations += 1
      if not solver.solve():
        return AtomQuboEncoding(
          "catalog-unsat", input_count, auxiliary_count, None, (), (),
          len(atoms), catalog_complete, iterations, coverage_clauses,
          f"{actual_solver} proved the compact atom catalogue UNSAT; "
          f"compatibility_clauses={compatibility_clauses}",
        )
      model = {literal for literal in solver.get_model() if literal > 0}
      selected = tuple(
        index for index in range(len(atoms)) if index + 1 in model
      )
      colors: dict[int, int] = {}
      for original_index in true_indices:
        color = 0
        for coordinate in range(auxiliary_count):
          color = (color << 1) | int(
            auxiliary_variables[original_index, coordinate] in model
          )
        colors[original_index] = color

      incompatible = 0
      for atom_index in selected:
        atom_variable = atom_index + 1
        atom = atoms[atom_index]
        for original_index in true_indices:
          row_index = (
            original_index << auxiliary_count
          ) | colors[original_index]
          if not atom.is_positive_index(row_index):
            continue
          clause = [-atom_variable]
          color = colors[original_index]
          for coordinate in range(auxiliary_count):
            variable = auxiliary_variables[original_index, coordinate]
            bit = (color >> (auxiliary_count - 1 - coordinate)) & 1
            clause.append(-variable if bit else variable)
          clause_key = tuple(clause)
          if clause_key in learned_compatibility:
            continue
          learned_compatibility.add(clause_key)
          solver.add_clause(clause)
          compatibility_clauses += 1
          incompatible += 1
      if incompatible:
        emit(
          "compact-compatibility", iteration=iterations,
          selected_atoms=len(selected), new_clauses=incompatible,
        )
        continue

      uncovered: list[int] = []
      for original_index, is_true in enumerate(table):
        if is_true:
          continue
        base = original_index << auxiliary_count
        for auxiliary_index in range(1 << auxiliary_count):
          row_index = base | auxiliary_index
          if any(atoms[index].is_positive_index(row_index) for index in selected):
            continue
          uncovered.append(row_index)
          if len(uncovered) >= coverage_batch_size:
            break
        if len(uncovered) >= coverage_batch_size:
          break
      if uncovered:
        for row_index in uncovered:
          clause = positive_atom_clause(row_index)
          if not clause:
            return AtomQuboEncoding(
              "catalog-unsat", input_count, auxiliary_count, None, (), (),
              len(atoms), catalog_complete, iterations, coverage_clauses,
              "a false lifted row is not covered by any compact atom",
            )
          solver.add_clause(clause)
          coverage_clauses += 1
        emit(
          "compact-coverage", iteration=iterations,
          selected_atoms=len(selected), new_clauses=len(uncovered),
        )
        continue

      lifted = tuple(atoms[index].lift_coefficients() for index in selected)
      coefficients = [0] * qubo_coefficient_count(variable_count)
      for atom_coefficients in lifted:
        for position, value in enumerate(atom_coefficients):
          coefficients[position] += value
      coefficients = list(_primitive_vector(coefficients))
      columns = tuple(
        tuple(
          (colors.get(original_index, 0) >> (
            auxiliary_count - 1 - coordinate
          )) & 1
          for original_index in range(1 << input_count)
        )
        for coordinate in range(auxiliary_count)
      )
      result = AtomQuboEncoding(
        "sat", input_count, auxiliary_count, tuple(coefficients), columns,
        selected, len(atoms), catalog_complete, iterations, coverage_clauses,
        f"constructed lazily with {actual_solver}; "
        f"compatibility_clauses={compatibility_clauses}",
        lifted,
        tuple(atoms[index].source for index in selected),
      )
      verified, message = verify_atom_qubo_encoding(predicate, result)
      if not verified:
        raise AssertionError(f"internal compact atom verification failed: {message}")
      return result

    return AtomQuboEncoding(
      "unknown", input_count, auxiliary_count, None, (), (), len(atoms),
      catalog_complete, iterations, coverage_clauses,
      "maximum compact atom iterations reached",
    )
  finally:
    solver.delete()

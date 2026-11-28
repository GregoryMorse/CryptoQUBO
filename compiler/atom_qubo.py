"""Construct ideal QUBOs with SAT over certified nonnegative atoms.

This module separates the discrete search for auxiliary Boolean functions from
the continuous coefficient problem.  Every atom in the catalogue is an exact
integer quadratic that is nonnegative on the complete Boolean cube.  SAT
chooses a set of atoms and one auxiliary label for every satisfying input.  The
sum of the chosen atoms is therefore already a valid QUBO; no LP or ILP is used
to recover coefficients after the SAT search.

The built-in catalogue contains every facet of the Boolean quadratic moment
polytope on at most ``max_local_arity`` coordinates (currently practical up to
four), lifted onto all coordinate subsets.  It is a sound but generally
incomplete subset of the facets on a larger cube.  Consequently:

* ``sat`` always means that a complete, exactly verified QUBO was constructed;
* ``catalog-unsat`` is a global impossibility result only when the catalogue is
  complete for the requested number of variables;
* otherwise ``catalog-unsat`` only asks for stronger atoms, not more coefficient
  optimization.

Coefficients are ordered as constant, linear terms, then lexicographic pairs,
matching :func:`sat_qubo.bool_qubo.qubo_energy`.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import gcd, lcm
from time import perf_counter
from typing import Callable, Iterable, Sequence


BitRow = tuple[int, ...]

__all__ = [
  "AtomQuboEncoding",
  "NonnegativeQuboAtom",
  "evaluate_qubo",
  "lifted_local_facet_catalog",
  "local_boolean_quadratic_facets",
  "qubo_coefficient_count",
  "qubo_features",
  "relation_consecutive_product_atoms",
  "single_false_row_consecutive_product_atom",
  "synthesize_atom_qubo",
  "synthesize_minimum_atom_qubo",
  "validate_nonnegative_atom",
  "verify_atom_qubo_encoding",
]


def qubo_coefficient_count(variable_count: int) -> int:
  """Return ``1 + q + choose(q, 2)`` for ``q`` Boolean variables."""

  if variable_count < 0:
    raise ValueError("variable_count must be nonnegative")
  return 1 + variable_count + variable_count * (variable_count - 1) // 2


def _pair_position(variable_count: int, first: int, second: int) -> int:
  if not 0 <= first < second < variable_count:
    raise ValueError("pair indices must satisfy 0 <= first < second < q")
  # Number of pairs beginning with an index smaller than ``first``.
  before = first * (2 * variable_count - first - 1) // 2
  return 1 + variable_count + before + second - first - 1


def qubo_features(values: Sequence[int | bool]) -> tuple[int, ...]:
  """Return the constant/linear/pair feature vector of one Boolean row."""

  bits = tuple(int(value) for value in values)
  if any(bit not in (0, 1) for bit in bits):
    raise ValueError("QUBO feature values must be Boolean")
  return (
    (1,)
    + bits
    + tuple(
      bits[first] * bits[second]
      for first in range(len(bits))
      for second in range(first + 1, len(bits))
    )
  )


def evaluate_qubo(
  coefficients: Sequence[int], values: Sequence[int | bool]
) -> int:
  """Evaluate an integer QUBO in constant/linear/pair order."""

  features = qubo_features(values)
  if len(coefficients) != len(features):
    raise ValueError(
      f"expected {len(features)} coefficients, got {len(coefficients)}"
    )
  return sum(int(coefficient) * feature for coefficient, feature in zip(
    coefficients, features
  ))


def _primitive_vector(values: Sequence[int]) -> tuple[int, ...]:
  divisor = 0
  for value in values:
    divisor = gcd(divisor, abs(int(value)))
  if divisor == 0:
    raise ValueError("the zero vector has no primitive normalization")
  return tuple(int(value) // divisor for value in values)


def _one_dimensional_integer_nullspace(
  rows: Sequence[Sequence[int]],
) -> tuple[int, ...] | None:
  """Return a primitive integer null vector when nullity is exactly one."""

  if not rows:
    return None
  column_count = len(rows[0])
  matrix = [[Fraction(value) for value in row] for row in rows]
  if any(len(row) != column_count for row in matrix):
    raise ValueError("ragged matrix")

  pivot_columns: list[int] = []
  pivot_row = 0
  for column in range(column_count):
    source = next(
      (row for row in range(pivot_row, len(matrix)) if matrix[row][column]),
      None,
    )
    if source is None:
      continue
    matrix[pivot_row], matrix[source] = matrix[source], matrix[pivot_row]
    pivot = matrix[pivot_row][column]
    matrix[pivot_row] = [value / pivot for value in matrix[pivot_row]]
    for row in range(len(matrix)):
      if row == pivot_row or not matrix[row][column]:
        continue
      multiplier = matrix[row][column]
      matrix[row] = [
        value - multiplier * pivot_value
        for value, pivot_value in zip(matrix[row], matrix[pivot_row])
      ]
    pivot_columns.append(column)
    pivot_row += 1
    if pivot_row == len(matrix):
      break

  free_columns = [
    column for column in range(column_count) if column not in pivot_columns
  ]
  if len(free_columns) != 1:
    return None
  free = free_columns[0]
  result = [Fraction(0) for _ in range(column_count)]
  result[free] = Fraction(1)
  for row, pivot in reversed(list(enumerate(pivot_columns))):
    result[pivot] = -sum(
      matrix[row][column] * result[column]
      for column in range(pivot + 1, column_count)
    )
  denominator = 1
  for value in result:
    denominator = lcm(denominator, value.denominator)
  return _primitive_vector([
    value.numerator * (denominator // value.denominator) for value in result
  ])


@lru_cache(maxsize=None)
def local_boolean_quadratic_facets(
  arity: int,
) -> tuple[tuple[int, ...], ...]:
  """Enumerate every primitive facet inequality on an ``arity``-cube.

  A local quadratic moment vector has affine dimension
  ``arity + choose(arity, 2)``.  Every facet contains that many affinely
  independent Boolean moment rows.  Enumerating those bases and checking the
  resulting integer normal on the entire cube gives an exact facet catalogue.
  The routine is intentionally bounded to arity four: arity five already has
  hundreds of millions of candidate bases.
  """

  if not 1 <= arity <= 4:
    raise ValueError("exact local facet enumeration supports arities 1..4")
  rows = tuple(product((0, 1), repeat=arity))
  features = tuple(qubo_features(row) for row in rows)
  affine_dimension = arity + arity * (arity - 1) // 2
  facets: set[tuple[int, ...]] = set()
  for indices in combinations(range(len(rows)), affine_dimension):
    normal = _one_dimensional_integer_nullspace(
      [features[index] for index in indices]
    )
    if normal is None:
      continue
    energies = tuple(
      sum(coefficient * feature for coefficient, feature in zip(normal, row))
      for row in features
    )
    if max(energies) <= 0:
      normal = tuple(-coefficient for coefficient in normal)
      energies = tuple(-energy for energy in energies)
    if min(energies) < 0 or max(energies) == 0:
      continue
    facets.add(_primitive_vector(normal))
  return tuple(sorted(facets))


@dataclass(frozen=True)
class NonnegativeQuboAtom:
  """A certified nonnegative integer QUBO on the full variable set."""

  coefficients: tuple[int, ...]
  support: tuple[int, ...]
  source: str = "custom"

  @property
  def variable_count(self) -> int:
    length = len(self.coefficients)
    # D = 1 + q(q+1)/2.
    q = 0
    while qubo_coefficient_count(q) < length:
      q += 1
    if qubo_coefficient_count(q) != length:
      raise ValueError("invalid QUBO coefficient count")
    return q

  def energy(self, values: Sequence[int | bool]) -> int:
    return evaluate_qubo(self.coefficients, values)


def _lift_local_coefficients(
  local: Sequence[int], support: Sequence[int], variable_count: int
) -> tuple[int, ...]:
  support = tuple(support)
  if tuple(sorted(support)) != support or len(set(support)) != len(support):
    raise ValueError("support indices must be unique and increasing")
  if support and (support[0] < 0 or support[-1] >= variable_count):
    raise ValueError("support index outside the full variable set")
  if len(local) != qubo_coefficient_count(len(support)):
    raise ValueError("local coefficient count does not match support")
  result = [0] * qubo_coefficient_count(variable_count)
  result[0] = int(local[0])
  for local_index, global_index in enumerate(support):
    result[1 + global_index] = int(local[1 + local_index])
  position = 1 + len(support)
  for local_first in range(len(support)):
    for local_second in range(local_first + 1, len(support)):
      result[_pair_position(
        variable_count,
        support[local_first],
        support[local_second],
      )] = int(local[position])
      position += 1
  return tuple(result)


def validate_nonnegative_atom(
  coefficients: Sequence[int],
  *,
  source: str = "custom",
) -> NonnegativeQuboAtom:
  """Validate and normalize a user-provided global nonnegative atom."""

  length = len(coefficients)
  variable_count = 0
  while qubo_coefficient_count(variable_count) < length:
    variable_count += 1
  if qubo_coefficient_count(variable_count) != length:
    raise ValueError("invalid QUBO coefficient count")
  integers = tuple(int(value) for value in coefficients)
  if any(integer != value for integer, value in zip(integers, coefficients)):
    raise ValueError("atom coefficients must be exact integers")
  primitive = _primitive_vector(integers)
  energies = tuple(
    evaluate_qubo(primitive, row)
    for row in product((0, 1), repeat=variable_count)
  )
  if max(energies) <= 0:
    primitive = tuple(-value for value in primitive)
    energies = tuple(-value for value in energies)
  if min(energies) < 0 or max(energies) == 0:
    raise ValueError("an atom must be nonnegative and nonzero on the cube")
  support = tuple(
    index
    for index in range(variable_count)
    if primitive[1 + index] != 0
    or any(
      primitive[_pair_position(variable_count, min(index, other), max(index, other))]
      != 0
      for other in range(variable_count)
      if other != index
    )
  )
  return NonnegativeQuboAtom(primitive, support, source)


@lru_cache(maxsize=None)
def lifted_local_facet_catalog(
  variable_count: int,
  max_local_arity: int = 4,
) -> tuple[NonnegativeQuboAtom, ...]:
  """Lift every exact local facet onto every coordinate subset."""

  if variable_count < 1:
    return ()
  max_local_arity = min(max_local_arity, variable_count, 4)
  if max_local_arity < 1:
    raise ValueError("max_local_arity must be positive")
  atoms: dict[tuple[int, ...], NonnegativeQuboAtom] = {}
  for arity in range(1, max_local_arity + 1):
    local_facets = local_boolean_quadratic_facets(arity)
    for support in combinations(range(variable_count), arity):
      for local in local_facets:
        global_coefficients = _lift_local_coefficients(
          local, support, variable_count
        )
        atoms.setdefault(
          global_coefficients,
          NonnegativeQuboAtom(
            global_coefficients,
            tuple(support),
            f"exact-local-facet-{arity}",
          ),
        )
  return tuple(atoms.values())


def _consecutive_product_coefficients(
  variable_count: int,
  support: Sequence[int],
  weights: Sequence[int],
  constant: int,
) -> tuple[int, ...] | None:
  """Return the primitive QUBO ``L(L-1)`` for an integer affine ``L``."""

  coefficients = [0] * qubo_coefficient_count(variable_count)
  coefficients[0] = constant * (constant - 1)
  for index, weight in zip(support, weights):
    coefficients[1 + index] = weight * weight + (2 * constant - 1) * weight
  for first in range(len(support)):
    for second in range(first + 1, len(support)):
      coefficients[_pair_position(
        variable_count, support[first], support[second]
      )] = 2 * weights[first] * weights[second]
  if not any(coefficients):
    return None
  return _primitive_vector(coefficients)


def _two_complete_subset_sum_weights(total: int) -> tuple[int, ...]:
  """Return the fewest weights whose subset sums leave gaps at most two."""

  if total < 0:
    raise ValueError("two-complete total must be nonnegative")
  if total == 0:
    return ()
  width = (total + 1).bit_length() - 1
  weights = [1 << index for index in range(1, width)]
  weights.append(total - sum(weights))
  weights.sort()
  reachable = 0
  for weight in weights:
    if not 1 <= weight <= reachable + 2:
      raise AssertionError("two-complete subset sums have a large gap")
    reachable += weight
  if reachable != total:
    raise AssertionError("two-complete subset sums have the wrong total")
  return tuple(weights)


def single_false_row_consecutive_product_atom(
  predicate: Callable[..., bool] | Sequence[bool],
  input_count: int,
  auxiliary_count: int,
) -> NonnegativeQuboAtom | None:
  """Return a balanced atom when exactly one semantic row is false.

  Complement the input coordinates so the excluded row is the all-one row and
  let ``S`` be their Hamming sum.  Two-complete auxiliary weights make the
  adjacent root pairs ``{A(z), A(z)+1}`` cover every value from zero through
  ``n-1``, while every subset sum is at most ``n-2``.  Therefore

  ``(S - A(z)) * (S - A(z) - 1)``

  is zero for every true Hamming weight ``0..n-1`` and positive for the false
  weight ``n``.  It is nonnegative everywhere because its affine argument is
  integer.  The required width is logarithmic in ``n`` and the construction
  applies to any excluded Boolean-cube vertex by coordinate complementation.
  """

  if input_count < 1 or auxiliary_count < 0:
    return None
  table = _predicate_table(predicate, input_count)
  false_rows = [index for index, value in enumerate(table) if not value]
  if len(false_rows) != 1:
    return None
  if input_count == 1:
    coefficients = [0] * qubo_coefficient_count(1 + auxiliary_count)
    if false_rows[0]:
      coefficients[1] = 1
    else:
      coefficients[0] = 1
      coefficients[1] = -1
    return NonnegativeQuboAtom(
      tuple(coefficients), (0,), "relation-single-false-row-linear"
    )
  auxiliary_weights = _two_complete_subset_sum_weights(input_count - 2)
  if len(auxiliary_weights) > auxiliary_count:
    return None

  excluded = false_rows[0]
  match_constant = 0
  input_weights = []
  for index in range(input_count):
    bit = (excluded >> (input_count - 1 - index)) & 1
    if bit:
      input_weights.append(1)
    else:
      match_constant += 1
      input_weights.append(-1)
  support = tuple(range(input_count)) + tuple(
    input_count + index for index in range(len(auxiliary_weights))
  )
  auxiliary_terms = tuple(-weight for weight in auxiliary_weights)
  candidates = []
  # Count matches and keep the excluded vertex at S=input_count.
  for constant, original_terms in (
    (match_constant, tuple(input_weights)),
    # Or count mismatches, shift the covered consecutive pairs to 1..n,
    # and keep the excluded vertex at S=0.  Trying both orientations greatly
    # reduces coefficients for vertices near either cube corner.
    (
      input_count - match_constant - 1,
      tuple(-weight for weight in input_weights),
    ),
  ):
    coefficients = _consecutive_product_coefficients(
      input_count + auxiliary_count,
      support,
      original_terms + auxiliary_terms,
      constant,
    )
    if coefficients is not None:
      candidates.append(coefficients)
  if not candidates:
    raise AssertionError("single-false-row atom unexpectedly vanished")
  coefficients = min(
    candidates,
    key=lambda values: (max(map(abs, values)), sum(map(abs, values))),
  )
  return NonnegativeQuboAtom(
    coefficients,
    support,
    "relation-single-false-row-balanced-product",
  )


def relation_consecutive_product_atoms(
  predicate: Callable[..., bool] | Sequence[bool],
  input_count: int,
  auxiliary_count: int,
  max_support: int = 5,
) -> tuple[NonnegativeQuboAtom, ...]:
  """Generate relation-compatible hypermetric atoms without optimization.

  For every signed unit-weight affine form

  ``L = constant + sum(sign_i * x_i)``

  the integer polynomial ``L(L-1)`` is nonnegative.  The transformation
  ``L -> 1-L`` leaves the atom unchanged, so the first sign is fixed positive.
  Constants are not guessed over an arbitrary range: exact set intersection
  retains only constants for which every true input has at least one auxiliary
  label with ``L`` equal to zero or one.

  These atoms are the Boolean-quadric image of switched hypermetric/cut
  inequalities.  They substantially strengthen bounded-coordinate facets; in
  particular, support five is enough for the direct SAT engine to rediscover a
  one-auxiliary 2-by-2 multiplier.
  """

  if input_count < 0 or auxiliary_count < 0:
    raise ValueError("input and auxiliary counts must be nonnegative")
  variable_count = input_count + auxiliary_count
  max_support = min(max_support, variable_count)
  if max_support < 1:
    return ()
  table = _predicate_table(predicate, input_count)
  original_rows = tuple(product((0, 1), repeat=input_count))
  auxiliary_rows = tuple(product((0, 1), repeat=auxiliary_count))
  true_rows = tuple(
    original_rows[index] for index, value in enumerate(table) if value
  )
  if not true_rows:
    return ()

  atoms: dict[tuple[int, ...], NonnegativeQuboAtom] = {}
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
          coefficients = _consecutive_product_coefficients(
            variable_count, support, weights, constant
          )
          if coefficients is None:
            continue
          atoms.setdefault(
            coefficients,
            NonnegativeQuboAtom(
              coefficients,
              tuple(support),
              f"relation-consecutive-product-{support_size}",
            ),
          )
  return tuple(atoms.values())


def _atom_positive_mask(
  atom: NonnegativeQuboAtom,
  variable_count: int,
  variable_masks: Sequence[int],
  cube_mask: int,
) -> int:
  """Expand one bounded-support atom's positive local rows to a bit mask."""

  support = atom.support
  result = 0
  for local in product((0, 1), repeat=len(support)):
    global_row = [0] * variable_count
    for index, bit in zip(support, local):
      global_row[index] = bit
    if atom.energy(global_row) <= 0:
      continue
    pattern_mask = cube_mask
    for index, bit in zip(support, local):
      pattern_mask &= (
        variable_masks[index]
        if bit
        else cube_mask ^ variable_masks[index]
      )
    result |= pattern_mask
  return result


@dataclass(frozen=True)
class AtomQuboEncoding:
  """A complete constructive result from :func:`synthesize_atom_qubo`."""

  status: str
  input_count: int
  auxiliary_count: int
  coefficients: tuple[int, ...] | None
  auxiliary_truth_columns: tuple[tuple[int, ...], ...]
  selected_atom_indices: tuple[int, ...]
  atom_count: int
  catalog_complete: bool
  sat_iterations: int
  coverage_clauses: int
  message: str = ""
  selected_atom_coefficients: tuple[tuple[int, ...], ...] = ()
  selected_atom_sources: tuple[str, ...] = ()


def _predicate_table(
  predicate: Callable[..., bool] | Sequence[bool], input_count: int
) -> tuple[bool, ...]:
  if callable(predicate):
    return tuple(
      bool(predicate(*row)) for row in product((0, 1), repeat=input_count)
    )
  table = tuple(bool(value) for value in predicate)
  if len(table) != 1 << input_count:
    raise ValueError("predicate table must contain exactly 2**input_count rows")
  return table


def verify_atom_qubo_encoding(
  predicate: Callable[..., bool] | Sequence[bool],
  encoding: AtomQuboEncoding,
) -> tuple[bool, str]:
  """Exhaustively verify nonnegativity and exact existential zero semantics."""

  if encoding.status != "sat" or encoding.coefficients is None:
    return False, "encoding does not contain a SAT coefficient vector"
  table = _predicate_table(predicate, encoding.input_count)
  q = encoding.input_count + encoding.auxiliary_count
  if len(encoding.coefficients) != qubo_coefficient_count(q):
    return False, "coefficient count is inconsistent with the encoding width"
  if encoding.selected_atom_coefficients:
    atom_sum = [0] * len(encoding.coefficients)
    for coefficients in encoding.selected_atom_coefficients:
      if len(coefficients) != len(atom_sum):
        return False, "a selected atom has the wrong coefficient count"
      for position, value in enumerate(coefficients):
        atom_sum[position] += value
    if _primitive_vector(atom_sum) != tuple(encoding.coefficients):
      return False, "selected atoms do not sum to the reported QUBO"
  for original_index, original in enumerate(product(
    (0, 1), repeat=encoding.input_count
  )):
    energies = tuple(
      evaluate_qubo(encoding.coefficients, original + auxiliary)
      for auxiliary in product((0, 1), repeat=encoding.auxiliary_count)
    )
    if min(energies) < 0:
      return False, f"negative energy at original row {original_index}"
    if table[original_index]:
      if 0 not in energies:
        return False, f"true row {original_index} has no zero witness"
    elif min(energies) < 1:
      return False, f"false row {original_index} is not separated"
  return True, "verified"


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


def synthesize_atom_qubo(
  predicate: Callable[..., bool] | Sequence[bool],
  input_count: int,
  auxiliary_count: int = 0,
  *,
  max_local_arity: int = 4,
  max_consecutive_product_support: int = 5,
  extra_atoms: Iterable[Sequence[int] | NonnegativeQuboAtom] = (),
  known_auxiliary_truth_columns: Sequence[Sequence[int | bool]] | None = None,
  sat_solver: str = "cadical",
  sat_conflict_budget: int | None = None,
  coverage_batch_size: int = 256,
  max_sat_iterations: int | None = None,
  progress: Callable[[str, dict[str, int | float | str]], None] | None = None,
) -> AtomQuboEncoding:
  """Construct an ideal existential QUBO using SAT and exact atoms only.

  ``predicate`` may be a callable or a truth table in lexicographic Boolean-row
  order.  A true input needs at least one zero-energy auxiliary label; every
  label of a false input must have positive energy.

  SAT variables choose both the atom subset and the auxiliary truth columns on
  true rows.  False-row coverage is separated lazily, so a 12--16 variable cube
  need not be inserted into the initial CNF.
  """

  if input_count < 0 or auxiliary_count < 0:
    raise ValueError("input and auxiliary counts must be nonnegative")
  if coverage_batch_size < 1:
    raise ValueError("coverage_batch_size must be positive")
  if sat_conflict_budget is not None and sat_conflict_budget < 1:
    raise ValueError("sat_conflict_budget must be positive")
  table = _predicate_table(predicate, input_count)
  started = perf_counter()

  def emit(stage: str, **statistics: int | float | str) -> None:
    if progress is not None:
      progress(stage, {"elapsed": perf_counter() - started, **statistics})

  variable_count = input_count + auxiliary_count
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
  if not any(table):
    coefficients = (1,) + (0,) * (qubo_coefficient_count(variable_count) - 1)
    return AtomQuboEncoding(
      "sat", input_count, auxiliary_count, coefficients,
      tuple(() for _ in range(auxiliary_count)), (), 0, True, 0, 0,
      "constant-one QUBO for an empty relation",
    )
  if all(table):
    coefficients = (0,) * qubo_coefficient_count(variable_count)
    columns = tuple((0,) * (1 << input_count) for _ in range(auxiliary_count))
    return AtomQuboEncoding(
      "sat", input_count, auxiliary_count, coefficients, columns, (), 0,
      True, 0, 0, "zero QUBO for the universal relation",
    )

  atom_by_coefficients = {
    atom.coefficients: atom
    for atom in lifted_local_facet_catalog(variable_count, max_local_arity)
  }
  if max_consecutive_product_support:
    for atom in relation_consecutive_product_atoms(
      table,
      input_count,
      auxiliary_count,
      max_consecutive_product_support,
    ):
      atom_by_coefficients.setdefault(atom.coefficients, atom)
  single_false_atom = single_false_row_consecutive_product_atom(
    table, input_count, auxiliary_count
  )
  if single_false_atom is not None:
    atom_by_coefficients.setdefault(
      single_false_atom.coefficients, single_false_atom
    )
  for extra in extra_atoms:
    atom = (
      validate_nonnegative_atom(extra.coefficients, source=extra.source)
      if isinstance(extra, NonnegativeQuboAtom)
      else validate_nonnegative_atom(extra)
    )
    if atom.variable_count != variable_count:
      raise ValueError("an extra atom has the wrong variable count")
    atom_by_coefficients.setdefault(atom.coefficients, atom)
  atoms = tuple(atom_by_coefficients.values())
  emit("catalog", raw_atoms=len(atoms))
  catalog_complete = variable_count <= 4 and max_local_arity >= variable_count
  if not atoms:
    return AtomQuboEncoding(
      "catalog-unsat", input_count, auxiliary_count, None, (), (), 0,
      catalog_complete, 0, 0, "the atom catalogue is empty",
    )

  solver, actual_solver = _make_solver(sat_solver)
  try:
    cube_size = 1 << variable_count
    cube_mask = (1 << cube_size) - 1
    variable_masks = []
    for variable in range(variable_count):
      mask = 0
      shift = variable_count - 1 - variable
      for row_index in range(cube_size):
        if (row_index >> shift) & 1:
          mask |= 1 << row_index
      variable_masks.append(mask)
    positive_masks = tuple(
      _atom_positive_mask(
        atom, variable_count, variable_masks, cube_mask
      )
      for atom in atoms
    )
    # A selected nonnegative atom must have some zero auxiliary label in every
    # true semantic fiber.  Remove atoms that fail this necessary condition
    # before allocating SAT variables; encoding the same fact as forbidden-
    # label clauses can be orders of magnitude larger at m >= 3.
    auxiliary_block_mask = (1 << (1 << auxiliary_count)) - 1
    true_indices = [index for index, value in enumerate(table) if value]
    usable = [
      index
      for index, positive_mask in enumerate(positive_masks)
      if all(
        (positive_mask & (
          auxiliary_block_mask << (original_index << auxiliary_count)
        ))
        != (auxiliary_block_mask << (original_index << auxiliary_count))
        for original_index in true_indices
      )
    ]
    atoms = tuple(atoms[index] for index in usable)
    positive_masks = tuple(positive_masks[index] for index in usable)
    emit("compatibility-filter", usable_atoms=len(atoms))
    if not atoms:
      return AtomQuboEncoding(
        "catalog-unsat", input_count, auxiliary_count, None, (), (), 0,
        catalog_complete, 0, 0,
        "no atom has a zero label in every true semantic fiber",
      )

    # Variables 1..len(atoms) select atoms.  One SAT variable per auxiliary
    # truth-table entry follows for each true original row.
    next_variable = len(atoms) + 1
    auxiliary_variables: dict[tuple[int, int], int] = {}
    for original_index in true_indices:
      for auxiliary_index in range(auxiliary_count):
        auxiliary_variables[original_index, auxiliary_index] = next_variable
        next_variable += 1
    if known_columns is not None:
      for original_index in true_indices:
        for auxiliary_index, column in enumerate(known_columns):
          variable = auxiliary_variables[original_index, auxiliary_index]
          solver.add_clause([
            variable if column[original_index] else -variable
          ])

    solver.add_clause(list(range(1, len(atoms) + 1)))
    # If an atom is selected, each chosen true-row auxiliary label must be in
    # that atom's zero set.  A clause forbids every positive label directly.
    original_rows = tuple(product((0, 1), repeat=input_count))
    auxiliary_rows = tuple(product((0, 1), repeat=auxiliary_count))
    for atom_index, positive_mask in enumerate(positive_masks, start=1):
      for original_index in true_indices:
        for auxiliary_index_value, auxiliary in enumerate(auxiliary_rows):
          lifted_index = (
            original_index << auxiliary_count
          ) | auxiliary_index_value
          if not ((positive_mask >> lifted_index) & 1):
            continue
          clause = [-atom_index]
          for auxiliary_index, bit in enumerate(auxiliary):
            variable = auxiliary_variables[original_index, auxiliary_index]
            clause.append(-variable if bit else variable)
          solver.add_clause(clause)
    emit(
      "cnf",
      variables=next_variable - 1,
      atoms=len(atoms),
      true_rows=len(true_indices),
    )

    def positive_atoms(row_index: int) -> list[int]:
      return [
        index
        for index, positive_mask in enumerate(positive_masks, start=1)
        if (positive_mask >> row_index) & 1
      ]

    false_mask = 0
    for original_index, value in enumerate(table):
      if not value:
        false_mask |= auxiliary_block_mask << (
          original_index << auxiliary_count
        )
    coverage_clauses = 0
    iterations = 0
    while max_sat_iterations is None or iterations < max_sat_iterations:
      iterations += 1
      if sat_conflict_budget is None:
        sat_status = solver.solve()
      else:
        solver.conf_budget(sat_conflict_budget)
        sat_status = solver.solve_limited(expect_interrupt=True)
      emit(
        "sat-iteration",
        iteration=iterations,
        status=str(sat_status),
        coverage_clauses=coverage_clauses,
      )
      if sat_status is None:
        return AtomQuboEncoding(
          "unknown", input_count, auxiliary_count, None, (), (), len(atoms),
          catalog_complete, iterations, coverage_clauses,
          f"{actual_solver} reached its conflict budget",
        )
      if not sat_status:
        return AtomQuboEncoding(
          "catalog-unsat", input_count, auxiliary_count, None, (), (),
          len(atoms), catalog_complete, iterations, coverage_clauses,
          f"{actual_solver} proved the selected atom catalogue UNSAT",
        )
      model = set(literal for literal in solver.get_model() if literal > 0)
      selected = tuple(
        index for index in range(len(atoms)) if index + 1 in model
      )
      covered_mask = 0
      for index in selected:
        covered_mask |= positive_masks[index]
      uncovered_mask = false_mask & (cube_mask ^ covered_mask)
      uncovered: list[int] = []
      while uncovered_mask and len(uncovered) < coverage_batch_size:
        least_bit = uncovered_mask & -uncovered_mask
        uncovered.append(least_bit.bit_length() - 1)
        uncovered_mask ^= least_bit
      if uncovered:
        for row_index in uncovered:
          clause = positive_atoms(row_index)
          if not clause:
            return AtomQuboEncoding(
              "catalog-unsat", input_count, auxiliary_count, None, (), (),
              len(atoms), catalog_complete, iterations, coverage_clauses,
              "a false row is not covered by any catalogue atom",
            )
          solver.add_clause(clause)
          coverage_clauses += 1
        continue

      # Once SAT has fixed the auxiliary truth columns, atom selection is an
      # ordinary set cover.  Rebuild it greedily from *all* atoms compatible
      # with that witness, which is usually much smaller than the arbitrary
      # positive phase assignment returned by a CDCL solver.
      chosen_lifted_rows = []
      for original_index in true_indices:
        auxiliary_value = 0
        for auxiliary_index in range(auxiliary_count):
          auxiliary_value <<= 1
          variable = auxiliary_variables[original_index, auxiliary_index]
          auxiliary_value |= int(variable in model)
        chosen_lifted_rows.append(
          (original_index << auxiliary_count) | auxiliary_value
        )
      compatible = [
        index
        for index, positive_mask in enumerate(positive_masks)
        if all(not ((positive_mask >> row) & 1) for row in chosen_lifted_rows)
      ]
      compressed: list[int] = []
      remaining = false_mask
      while remaining:
        best = max(
          compatible,
          key=lambda index: (positive_masks[index] & remaining).bit_count(),
        )
        gain = positive_masks[best] & remaining
        if not gain:
          raise AssertionError("SAT atom cover vanished during compression")
        compressed.append(best)
        compatible.remove(best)
        remaining &= cube_mask ^ gain
      selected = tuple(compressed)

      coefficients = [0] * qubo_coefficient_count(variable_count)
      for index in selected:
        for position, value in enumerate(atoms[index].coefficients):
          coefficients[position] += value
      if any(coefficients):
        coefficients = list(_primitive_vector(coefficients))
      columns = []
      for auxiliary_index in range(auxiliary_count):
        column = []
        for original_index, is_true in enumerate(table):
          if not is_true:
            column.append(0)
          else:
            variable = auxiliary_variables[original_index, auxiliary_index]
            column.append(int(variable in model))
        columns.append(tuple(column))
      result = AtomQuboEncoding(
        "sat", input_count, auxiliary_count, tuple(coefficients),
        tuple(columns), selected, len(atoms), catalog_complete, iterations,
        coverage_clauses, f"constructed with {actual_solver}",
        tuple(atoms[index].coefficients for index in selected),
        tuple(atoms[index].source for index in selected),
      )
      verified, message = verify_atom_qubo_encoding(predicate, result)
      if not verified:
        raise AssertionError(f"internal atom-QUBO verification failed: {message}")
      return result

    return AtomQuboEncoding(
      "unknown", input_count, auxiliary_count, None, (), (), len(atoms),
      catalog_complete, iterations, coverage_clauses,
      "maximum SAT/coverage iterations reached",
    )
  finally:
    solver.delete()


def synthesize_minimum_atom_qubo(
  predicate: Callable[..., bool] | Sequence[bool],
  input_count: int,
  maximum_auxiliaries: int,
  **kwargs,
) -> AtomQuboEncoding:
  """Try auxiliary widths in increasing order within the chosen catalogue."""

  if maximum_auxiliaries < 0:
    raise ValueError("maximum_auxiliaries must be nonnegative")
  last_result: AtomQuboEncoding | None = None
  for auxiliary_count in range(maximum_auxiliaries + 1):
    result = synthesize_atom_qubo(
      predicate, input_count, auxiliary_count, **kwargs
    )
    if result.status in ("sat", "unknown"):
      return result
    last_result = result
  assert last_result is not None
  return last_result

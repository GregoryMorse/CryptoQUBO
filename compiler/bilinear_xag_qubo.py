"""QUBO-aware synthesis and compilation of bilinear XOR--AND graphs.

For a bilinear map ``F_2^r x F_2^s -> F_2^t``, a rank-one product is

``(<a, x> mod 2) AND (<b, y> mod 2)``.

An ordinary XAG optimizer minimizes the number of such products.  That is not
the right objective for QUBO compilation: affine input forms and output XORs
also need integer quotient bits, while identical witness truth columns can be
shared globally.  This module therefore provides two complementary pieces:

* a native XOR-SAT model for rank-one tensor decompositions;
* a solver-free compiler that globally deduplicates physical truth columns
  and exactly optimizes the small output XOR equation basis.

The coefficient construction uses only exact integer identities.  SAT is used
to choose a circuit, never to choose QUBO coefficients.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import product
from time import monotonic
from typing import Iterable, Mapping, Sequence

from .gf2_circuit_qubo import _Affine, _Polynomial
from .gf2_inversion_qubo import mul_gf2_4_bits
from .xor_basis_qubo import optimize_xor_equation_basis


__all__ = [
  "BilinearProduct",
  "BilinearQuboCost",
  "BilinearQubo",
  "BilinearSearchResult",
  "compile_mul_gf2_4_bilinear_qubo",
  "known_mul_gf2_4_bilinear_decomposition",
  "mul_gf2_4_bilinear_tensor",
  "score_mul_gf2_4_bilinear_decomposition",
  "search_mul_gf2_4_bilinear_decompositions",
  "verify_mul_gf2_4_bilinear_decomposition",
  "verify_mul_gf2_4_bilinear_qubo",
]


TruthColumn = tuple[int, ...]


@dataclass(frozen=True, order=True)
class BilinearProduct:
  """One rank-one product and the outputs to which it contributes."""

  left_mask: int
  right_mask: int
  output_mask: int

  def __post_init__(self) -> None:
    if not 1 <= self.left_mask < 16:
      raise ValueError("left_mask must be a nonzero four-bit mask")
    if not 1 <= self.right_mask < 16:
      raise ValueError("right_mask must be a nonzero four-bit mask")
    if not 1 <= self.output_mask < 16:
      raise ValueError("output_mask must be a nonzero four-bit mask")


@dataclass(frozen=True)
class BilinearQuboCost:
  """Fast positive-form truth-column cost for one decomposition."""

  auxiliary_count: int
  product_columns: int
  input_quotient_columns: int
  output_quotient_columns: int


@dataclass(frozen=True)
class BilinearQubo:
  """An exact direct QUBO compiled from a bilinear decomposition."""

  decomposition: tuple[BilinearProduct, ...]
  constant: int
  terms: tuple[tuple[str, str, int], ...]
  semantic_variables: tuple[str, ...]
  auxiliary_variables: tuple[str, ...]
  auxiliary_truth_columns: tuple[tuple[str, TruthColumn], ...]
  range_penalty_weight: int
  atom_absolute_bound: int
  input_parity_count: int
  output_equation_count: int
  output_bases_checked: int

  @property
  def auxiliary_count(self) -> int:
    return len(self.auxiliary_variables)

  @property
  def variable_count(self) -> int:
    return len(self.semantic_variables) + self.auxiliary_count

  @property
  def maximum_absolute_coefficient(self) -> int:
    return max(
      [abs(self.constant)]
      + [abs(value) for _, _, value in self.terms]
    )

  def energy(self, values: Mapping[str, int | bool]) -> int:
    return self.constant + sum(
      coefficient * int(values[first]) * int(values[second])
      for first, second, coefficient in self.terms
    )

  def satisfying_assignment(
      self,
      input_bits: Sequence[int | bool],
  ) -> dict[str, int]:
    if len(input_bits) != 8:
      raise ValueError("GF(2^4) multiplication needs eight input bits")
    inputs = tuple(map(int, input_bits))
    output = tuple(mul_gf2_4_bits(inputs[:4], inputs[4:]))
    values = dict(zip(self.semantic_variables, inputs + output))
    row = 0
    for bit in inputs:
      row = (row << 1) | bit
    values.update(
      (name, column[row])
      for name, column in self.auxiliary_truth_columns
    )
    return values


@dataclass(frozen=True)
class BilinearSearchResult:
  """Bounded output of the native XOR-SAT decomposition search."""

  status: str
  decompositions: tuple[tuple[BilinearProduct, ...], ...]
  elapsed_seconds: float
  sat_variables: int
  sat_clauses: int
  xor_clauses: int
  message: str


def _parity(mask: int, value: int) -> int:
  return (mask & value).bit_count() & 1


def _bits_to_integer(bits: Sequence[int | bool]) -> int:
  return sum(int(bit) << index for index, bit in enumerate(bits))


def mul_gf2_4_bilinear_tensor() -> tuple[int, ...]:
  """Return the 64 bilinear tensor entries in output/left/right order."""

  result = []
  for output in range(4):
    for left in range(4):
      for right in range(4):
        first = tuple(int(index == left) for index in range(4))
        second = tuple(int(index == right) for index in range(4))
        result.append(int(mul_gf2_4_bits(first, second)[output]))
  return tuple(result)


def known_mul_gf2_4_bilinear_decomposition(
) -> tuple[BilinearProduct, ...]:
  """Return the nine-product recursive Karatsuba decomposition."""

  return tuple(map(
    lambda values: BilinearProduct(*values),
    (
      (5, 5, 15), (10, 10, 5), (15, 15, 10),
      (1, 1, 1), (2, 2, 2), (3, 3, 3),
      (4, 4, 4), (8, 8, 8), (12, 12, 12),
    ),
  ))


def verify_mul_gf2_4_bilinear_decomposition(
    decomposition: Sequence[BilinearProduct | Sequence[int]],
) -> tuple[bool, str]:
  """Exhaustively verify a rank-one decomposition on all 256 inputs."""

  products = tuple(
    value if isinstance(value, BilinearProduct)
    else BilinearProduct(*map(int, value))
    for value in decomposition
  )
  for left in range(16):
    for right in range(16):
      actual = 0
      for term in products:
        if (
            _parity(term.left_mask, left)
            and _parity(term.right_mask, right)
        ):
          actual ^= term.output_mask
      expected = _bits_to_integer(mul_gf2_4_bits(
        tuple((left >> index) & 1 for index in range(4)),
        tuple((right >> index) & 1 for index in range(4)),
      ))
      if actual != expected:
        return (
          False,
          f"decomposition fails at ({left}, {right}): "
          f"got {actual}, expected {expected}",
        )
  return True, f"verified all 256 inputs using {len(products)} products"


def _canonical_column(column: Sequence[int | bool]) -> TruthColumn:
  direct = tuple(map(int, column))
  complement = tuple(1 - value for value in direct)
  return min(direct, complement)


def score_mul_gf2_4_bilinear_decomposition(
    decomposition: Sequence[BilinearProduct | Sequence[int]],
) -> BilinearQuboCost:
  """Quickly score a circuit before exact basis optimization/compilation.

  This uses the direct positive quotient form for each affine input and each
  semantic output.  It still performs global truth-column sharing, so it is a
  substantially better ranking objective than AND count or XOR fan-in.
  """

  products = tuple(
    value if isinstance(value, BilinearProduct)
    else BilinearProduct(*map(int, value))
    for value in decomposition
  )
  verified, message = verify_mul_gf2_4_bilinear_decomposition(products)
  if not verified:
    raise ValueError(message)
  input_rows = tuple(product((0, 1), repeat=8))
  output_rows = tuple(
    tuple(mul_gf2_4_bits(row[:4], row[4:]))
    for row in input_rows
  )
  semantic = {
    _canonical_column(row[index] for row in input_rows)
    for index in range(8)
  }
  semantic.update(
    _canonical_column(row[index] for row in output_rows)
    for index in range(4)
  )
  columns = set(semantic)

  gate_columns = []
  for term in products:
    column = tuple(
      _parity(term.left_mask, _bits_to_integer(row[:4]))
      & _parity(term.right_mask, _bits_to_integer(row[4:]))
      for row in input_rows
    )
    gate_columns.append(column)
    columns.add(_canonical_column(column))
  product_count = len(columns - semantic)

  for side in (0, 1):
    offset = 0 if side == 0 else 4
    for mask in {
        (term.left_mask if side == 0 else term.right_mask)
        for term in products
    }:
      support = tuple(
        offset + index for index in range(4) if (mask >> index) & 1
      )
      if len(support) == 1:
        continue
      quotients = tuple(
        sum(row[index] for index in support) // 2
        for row in input_rows
      )
      for position in range(max(quotients).bit_length()):
        columns.add(_canonical_column(
          (value >> position) & 1 for value in quotients
        ))
  input_count = len(columns - semantic) - product_count

  before_outputs = len(columns - semantic)
  for output in range(4):
    active = tuple(
      index for index, term in enumerate(products)
      if (term.output_mask >> output) & 1
    )
    quotients = tuple(
      (
        sum(gate_columns[index][row] for index in active)
        - output_rows[row][output]
      ) // 2
      for row in range(len(input_rows))
    )
    if min(quotients) < 0:
      raise AssertionError("a valid output parity had a negative quotient")
    for position in range(max(quotients).bit_length()):
      columns.add(_canonical_column(
        (value >> position) & 1 for value in quotients
      ))
  output_count = len(columns - semantic) - before_outputs
  return BilinearQuboCost(
    len(columns - semantic),
    product_count,
    input_count,
    output_count,
  )


def _column_form(
    column: Sequence[int | bool],
    *,
    prefix: str,
    column_forms: dict[TruthColumn, _Affine],
    auxiliary_columns: dict[str, TruthColumn],
) -> _Affine:
  direct = tuple(map(int, column))
  canonical = _canonical_column(direct)
  if canonical not in column_forms:
    name = f"{prefix}_{len(auxiliary_columns)}"
    column_forms[canonical] = _Affine.variable(name)
    auxiliary_columns[name] = canonical
  canonical_form = column_forms[canonical]
  if direct == canonical:
    return canonical_form
  return _Affine(1, ()).plus(canonical_form.scaled(-1))


def compile_mul_gf2_4_bilinear_qubo(
    decomposition: Sequence[BilinearProduct | Sequence[int]],
) -> BilinearQubo:
  """Compile a verified bilinear decomposition to an exact integer QUBO.

  All 256 legal circuit traces are evaluated first.  Identical truth columns
  (including complements) share one physical variable.  The four output XOR
  equations are then changed by every invertible GF(2) row basis and pivot
  orientation, choosing the basis with the fewest additional quotient truth
  columns.
  """

  products = tuple(
    value if isinstance(value, BilinearProduct)
    else BilinearProduct(*map(int, value))
    for value in decomposition
  )
  verified, message = verify_mul_gf2_4_bilinear_decomposition(products)
  if not verified:
    raise ValueError(message)

  input_rows = tuple(product((0, 1), repeat=8))
  output_rows = tuple(
    tuple(mul_gf2_4_bits(row[:4], row[4:]))
    for row in input_rows
  )
  semantic_names = (
    tuple(f"x{index}" for index in range(8))
    + tuple(f"y{index}" for index in range(4))
  )
  column_forms: dict[TruthColumn, _Affine] = {}
  auxiliary_columns: dict[str, TruthColumn] = {}
  for index, name in enumerate(semantic_names):
    if index < 8:
      column = tuple(row[index] for row in input_rows)
    else:
      column = tuple(row[index - 8] for row in output_rows)
    canonical = _canonical_column(column)
    form = _Affine.variable(name)
    column_forms[canonical] = (
      form if column == canonical
      else _Affine(1, ()).plus(form.scaled(-1))
    )

  atom = _Polynomial()
  ranges = _Polynomial()
  outputs = _Polynomial()
  parity_cache: dict[tuple[int, int], _Affine] = {}
  input_parity_count = 0

  def parity_form(side: int, mask: int) -> _Affine:
    nonlocal input_parity_count
    key = side, mask
    if key in parity_cache:
      return parity_cache[key]
    offset = 0 if side == 0 else 4
    support = tuple(
      offset + index for index in range(4) if (mask >> index) & 1
    )
    if len(support) == 1:
      result = _Affine.variable(f"x{support[0]}")
      parity_cache[key] = result
      return result
    parity_values = tuple(
      sum(row[index] for index in support) & 1 for row in input_rows
    )
    quotient_values = tuple(
      (sum(row[index] for index in support) - parity) // 2
      for row, parity in zip(input_rows, parity_values)
    )
    quotient_forms = []
    for position in range(max(quotient_values).bit_length()):
      quotient_forms.append(_column_form(
        tuple((value >> position) & 1 for value in quotient_values),
        prefix="input_q",
        column_forms=column_forms,
        auxiliary_columns=auxiliary_columns,
      ))
    result = _Affine.from_terms({
      f"x{index}": 1 for index in support
    })
    for position, quotient in enumerate(quotient_forms):
      result = result.plus(quotient.scaled(-2 * (1 << position)))
    ranges.add_square(result)
    ranges.add_affine(result, -1)
    input_parity_count += 1
    parity_cache[key] = result
    return result

  gate_labels = tuple(f"g{index}" for index in range(len(products)))
  gate_forms: dict[str, _Affine] = {}
  trace_assignments = []
  for row_index, (inputs, expected) in enumerate(zip(input_rows, output_rows)):
    assignment = {
      f"x{index}": inputs[index] for index in range(8)
    }
    assignment.update({
      f"y{index}": expected[index] for index in range(4)
    })
    trace_assignments.append(assignment)

  for index, term in enumerate(products):
    left = parity_form(0, term.left_mask)
    right = parity_form(1, term.right_mask)
    gate_column = tuple(
      _parity(term.left_mask, _bits_to_integer(row[:4]))
      & _parity(term.right_mask, _bits_to_integer(row[4:]))
      for row in input_rows
    )
    output = _column_form(
      gate_column,
      prefix="product",
      column_forms=column_forms,
      auxiliary_columns=auxiliary_columns,
    )
    gate_forms[gate_labels[index]] = output
    for row, value in zip(trace_assignments, gate_column):
      row[gate_labels[index]] = value
    # Exact AND atom on the Boolean slice.
    atom.add_product(left, right)
    atom.add_product(left, output, -2)
    atom.add_product(right, output, -2)
    atom.add_affine(output, 3)

  equation_supports = tuple(
    tuple(
      gate_labels[index]
      for index, term in enumerate(products)
      if (term.output_mask >> output) & 1
    ) + (f"y{output}",)
    for output in range(4)
  )
  optimized = optimize_xor_equation_basis(
    equation_supports,
    trace_assignments,
    reusable_truth_columns=tuple(column_forms),
  )
  for equation in optimized.equations:
    difference = _Affine(0, ())
    for label in equation.support:
      form = (
        gate_forms[label] if label in gate_forms
        else _Affine.variable(label)
      )
      difference = difference.plus(
        form.scaled(-1 if label == equation.pivot else 1)
      )
    for position, column in enumerate(
        equation.quotient_truth_columns
    ):
      quotient = _column_form(
        column,
        prefix="output_q",
        column_forms=column_forms,
        auxiliary_columns=auxiliary_columns,
      )
      difference = difference.plus(
        quotient.scaled(-2 * (1 << position))
      )
    outputs.add_square(difference)

  atom_bound = atom.absolute_bound()
  dominance = atom_bound // 2 + 1 if parity_cache else 0
  total = atom.copy()
  total.add_polynomial(outputs)
  if dominance:
    total.add_polynomial(ranges, dominance)
  auxiliary_names = tuple(sorted(auxiliary_columns))
  return BilinearQubo(
    products,
    total.constant,
    tuple(
      (first, second, coefficient)
      for (first, second), coefficient in sorted(total.terms.items())
    ),
    semantic_names,
    auxiliary_names,
    tuple(
      (name, auxiliary_columns[name]) for name in auxiliary_names
    ),
    dominance,
    atom_bound,
    input_parity_count,
    len(optimized.equations),
    optimized.bases_checked,
  )


def verify_mul_gf2_4_bilinear_qubo(
    encoding: BilinearQubo,
) -> tuple[bool, str]:
  """Verify the trace zeros and the exact range/dominance certificate."""

  verified, message = verify_mul_gf2_4_bilinear_decomposition(
    encoding.decomposition
  )
  if not verified:
    return False, message
  if (
      encoding.range_penalty_weight
      and 2 * encoding.range_penalty_weight
      <= encoding.atom_absolute_bound
  ):
    return False, "range penalties do not dominate the atom lower bound"
  for inputs in product((0, 1), repeat=8):
    values = encoding.satisfying_assignment(inputs)
    if set(values) != set(
        encoding.semantic_variables + encoding.auxiliary_variables
    ):
      return False, "a satisfying trace does not assign every variable"
    if encoding.energy(values) != 0:
      return False, f"the satisfying trace {inputs} is not a zero"
  return (
    True,
    "verified all 256 satisfying traces; rank-one AND exactness, output "
    "parity squares, and the integer range/dominance lemma prove the "
    "projected zero set",
  )


def _add_xor_chain(
    clauses: list[list[int]],
    variables: Sequence[int],
    right_hand_side: bool,
    new_variable,
) -> None:
  """Translate one parity equation to a short Tseitin XOR chain."""

  def add_xor(output: int, first: int, second: int) -> None:
    clauses.extend((
      [-first, -second, -output],
      [-first, second, output],
      [first, -second, output],
      [first, second, -output],
    ))

  if not variables:
    if right_hand_side:
      clauses.append([])
    return
  if len(variables) == 1:
    clauses.append([
      variables[0] if right_hand_side else -variables[0]
    ])
    return
  accumulator = new_variable()
  add_xor(accumulator, variables[0], variables[1])
  for variable in variables[2:]:
    updated = new_variable()
    add_xor(updated, accumulator, variable)
    accumulator = updated
  clauses.append([
    accumulator if right_hand_side else -accumulator
  ])


def search_mul_gf2_4_bilinear_decompositions(
    *,
    product_count: int = 9,
    maximum_models: int = 1,
    backend: str = "cadical",
    maximum_input_quotients: int | None = None,
) -> BilinearSearchResult:
  """Find bilinear decompositions with SAT and no coefficient arithmetic.

  ``backend="cadical"`` uses a pure CNF XOR chain.  The optional
  ``backend="cryptominisat"`` keeps the 64 tensor equations as native XORs.
  The method is intentionally satisfiable-first: a too-small product count may
  be much harder than a count at which a decomposition exists.
  """

  if product_count <= 0:
    raise ValueError("product_count must be positive")
  if maximum_models <= 0:
    raise ValueError("maximum_models must be positive")
  if backend not in {"cadical", "cryptominisat"}:
    raise ValueError("backend must be 'cadical' or 'cryptominisat'")
  if (
      maximum_input_quotients is not None
      and maximum_input_quotients < 0
  ):
    raise ValueError("maximum_input_quotients must be nonnegative")

  next_variable = 0
  clauses: list[list[int]] = []
  xor_equations: list[tuple[tuple[int, ...], bool]] = []

  def new_variable() -> int:
    nonlocal next_variable
    next_variable += 1
    return next_variable

  def add_and(output: int, inputs: Sequence[int]) -> None:
    clauses.extend([[-output, value] for value in inputs])
    clauses.append([output] + [-value for value in inputs])

  slots = []
  for _ in range(product_count):
    left = tuple(new_variable() for _ in range(4))
    right = tuple(new_variable() for _ in range(4))
    output = tuple(new_variable() for _ in range(4))
    clauses.extend((list(left), list(right), list(output)))
    pair = tuple(
      tuple(new_variable() for _ in range(4)) for _ in range(4)
    )
    for first in range(4):
      for second in range(4):
        add_and(pair[first][second], (
          left[first], right[second],
        ))
    tensor = tuple(
      tuple(
        tuple(new_variable() for _ in range(4)) for _ in range(4)
      )
      for _ in range(4)
    )
    for first in range(4):
      for second in range(4):
        for out in range(4):
          add_and(tensor[first][second][out], (
            pair[first][second], output[out],
          ))
    slots.append((left, right, output, tensor))

  # Optional QUBO-aware guidance.  A mask of Hamming weight one needs no
  # quotient; weights two/three need one; weight four needs two.  Detecting the
  # distinct masks used on each input side lets SAT cap that exact positive-form
  # input-quotient cost before any circuit is compiled.
  if maximum_input_quotients is not None:
    from pysat.card import CardEnc, EncType

    weighted_used = []
    for side in (0, 1):
      selectors = []
      for slot in slots:
        bits = slot[side]
        choices = []
        for mask in range(1, 16):
          selected = new_variable()
          choices.append(selected)
          for index, bit in enumerate(bits):
            clauses.append([
              -selected,
              bit if (mask >> index) & 1 else -bit,
            ])
          clauses.append([
            selected,
            *(
              -bit if (mask >> index) & 1 else bit
              for index, bit in enumerate(bits)
            ),
          ])
        selectors.append(tuple(choices))
      for mask in range(1, 16):
        used = new_variable()
        mask_selectors = tuple(
          selector[mask - 1] for selector in selectors
        )
        clauses.extend([[-selected, used] for selected in mask_selectors])
        clauses.append([-used, *mask_selectors])
        cost = ((mask.bit_count() // 2).bit_length())
        if cost:
          weighted_used.append(used)
        if cost == 2:
          duplicate = new_variable()
          clauses.extend(([-duplicate, used], [duplicate, -used]))
          weighted_used.append(duplicate)
    cardinality = CardEnc.atmost(
      lits=weighted_used,
      bound=maximum_input_quotients,
      top_id=next_variable,
      encoding=EncType.seqcounter,
    )
    next_variable = max(next_variable, cardinality.nv)
    clauses.extend(cardinality.clauses)

  target = mul_gf2_4_bilinear_tensor()
  for position, expected in enumerate(target):
    out = position // 16
    left = (position % 16) // 4
    right = position % 4
    variables = tuple(
      slot[3][left][right][out] for slot in slots
    )
    if backend == "cryptominisat":
      xor_equations.append((variables, bool(expected)))
    else:
      _add_xor_chain(
        clauses, variables, bool(expected), new_variable
      )

  started = monotonic()
  models = []
  try:
    if backend == "cryptominisat":
      from pycryptosat import Solver

      solver = Solver(threads=1)
      solver.add_clauses(clauses)
      for variables, expected in xor_equations:
        solver.add_xor_clause(list(variables), expected)

      def solve():
        return solver.solve()

      def block(clause):
        solver.add_clause(clause)
    else:
      from pysat.solvers import Solver

      solver = Solver(name="cadical195", bootstrap_with=clauses)

      def solve():
        satisfiable = solver.solve()
        if not satisfiable:
          return False, None
        raw = solver.get_model()
        assignment = [False] * (next_variable + 1)
        for literal in raw:
          if abs(literal) <= next_variable:
            assignment[abs(literal)] = literal > 0
        return True, assignment

      def block(clause):
        solver.add_clause(clause)

    while len(models) < maximum_models:
      satisfiable, assignment = solve()
      if not satisfiable:
        break
      decomposition = []
      descriptor_variables = []
      for left, right, output, _tensor in slots:
        left_mask = sum(
          1 << index for index, variable in enumerate(left)
          if assignment[variable]
        )
        right_mask = sum(
          1 << index for index, variable in enumerate(right)
          if assignment[variable]
        )
        output_mask = sum(
          1 << index for index, variable in enumerate(output)
          if assignment[variable]
        )
        decomposition.append(BilinearProduct(
          left_mask, right_mask, output_mask
        ))
        descriptor_variables.extend(left + right + output)
      verified, message = verify_mul_gf2_4_bilinear_decomposition(
        decomposition
      )
      if not verified:
        raise AssertionError(f"SAT returned a bad tensor: {message}")
      models.append(tuple(decomposition))
      block([
        -variable if assignment[variable] else variable
        for variable in descriptor_variables
      ])
  except ImportError as error:
    return BilinearSearchResult(
      "unavailable",
      (),
      monotonic() - started,
      next_variable,
      len(clauses),
      len(xor_equations),
      str(error),
    )
  finally:
    if "solver" in locals() and hasattr(solver, "delete"):
      solver.delete()

  status = "sat" if models else "unsat"
  return BilinearSearchResult(
    status,
    tuple(models),
    monotonic() - started,
    next_variable,
    len(clauses),
    len(xor_equations),
    (
      f"found {len(models)} verified decomposition(s)"
      if models else
      (
        f"no {product_count}-product decomposition satisfies the input "
        f"quotient cap {maximum_input_quotients}"
        if maximum_input_quotients is not None else
        f"no {product_count}-product decomposition exists"
      )
    ),
  )

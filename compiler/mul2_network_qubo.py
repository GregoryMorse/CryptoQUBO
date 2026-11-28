"""Synthesize and compile networks of fused ``GF(2^2)`` multiplier atoms.

The checked-in two-output ``MUL_GF2_2`` QUBO costs four physical columns:
two output bits and two private witnesses.  Treating its three scalar products
as separate AND gates loses this fusion and is substantially more expensive.

This module searches the correct discrete space.  SAT chooses, for every
atom, two linear forms of the left operand, two linear forms of the right
operand, and two linear output embeddings.  Native XOR equations require the
sum of the resulting atom tensors to equal multiplication in ``GF(2^4)``.
No QUBO coefficients or integer arithmetic occur in the search.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import product
from time import monotonic
from typing import Mapping, Sequence

from .bilinear_xag_qubo import _canonical_column
from .gf2_circuit_qubo import (
  _Affine,
  _MUL_GF2_2_COEFFICIENTS,
  _Polynomial,
)
from .gf2_inversion_qubo import (
  _mul_gf2_2,
  _mul_gf2_2_gadget_witnesses,
  mul_gf2_4_bits,
)
from .xor_basis_qubo import optimize_xor_equation_basis


__all__ = [
  "EmbeddedMul2Atom",
  "Mul2NetworkCost",
  "Mul2NetworkQubo",
  "Mul2NetworkSearchResult",
  "compile_mul_gf2_4_mul2_network_qubo",
  "known_mul_gf2_4_mul2_network",
  "score_mul_gf2_4_mul2_network",
  "search_mul_gf2_4_mul2_networks",
  "verify_mul_gf2_4_mul2_network",
  "verify_mul_gf2_4_mul2_network_qubo",
]


TruthColumn = tuple[int, ...]


@dataclass(frozen=True, order=True)
class EmbeddedMul2Atom:
  left_masks: tuple[int, int]
  right_masks: tuple[int, int]
  output_masks: tuple[int, int]

  def __post_init__(self) -> None:
    for name, masks in (
        ("left", self.left_masks),
        ("right", self.right_masks),
        ("output", self.output_masks),
    ):
      if len(masks) != 2:
        raise ValueError(f"{name}_masks must contain two masks")
      if any(not 1 <= mask < 16 for mask in masks):
        raise ValueError(f"{name}_masks must be nonzero four-bit masks")
      if masks[0] == masks[1]:
        raise ValueError(f"{name}_masks must be linearly independent")


@dataclass(frozen=True)
class Mul2NetworkCost:
  auxiliary_count: int
  atom_columns: int
  input_quotient_columns: int
  output_quotient_columns: int


@dataclass(frozen=True)
class Mul2NetworkQubo:
  atoms: tuple[EmbeddedMul2Atom, ...]
  constant: int
  terms: tuple[tuple[str, str, int], ...]
  semantic_variables: tuple[str, ...]
  auxiliary_variables: tuple[str, ...]
  auxiliary_truth_columns: tuple[tuple[str, TruthColumn], ...]
  range_penalty_weight: int
  atom_absolute_bound: int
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
      self, input_bits: Sequence[int | bool]
  ) -> dict[str, int]:
    if len(input_bits) != 8:
      raise ValueError("GF(2^4) multiplication needs eight input bits")
    inputs = tuple(map(int, input_bits))
    outputs = tuple(mul_gf2_4_bits(inputs[:4], inputs[4:]))
    values = dict(zip(self.semantic_variables, inputs + outputs))
    row = 0
    for bit in inputs:
      row = (row << 1) | bit
    values.update(
      (name, column[row])
      for name, column in self.auxiliary_truth_columns
    )
    return values


@dataclass(frozen=True)
class Mul2NetworkSearchResult:
  status: str
  networks: tuple[tuple[EmbeddedMul2Atom, ...], ...]
  elapsed_seconds: float
  sat_variables: int
  sat_clauses: int
  xor_clauses: int
  message: str


def _parity(mask: int, value: int) -> int:
  return (mask & value).bit_count() & 1


def _bits_to_integer(bits: Sequence[int | bool]) -> int:
  return sum(int(bit) << index for index, bit in enumerate(bits))


def known_mul_gf2_4_mul2_network() -> tuple[EmbeddedMul2Atom, ...]:
  """Return the recursive three-atom tower network."""

  return (
    EmbeddedMul2Atom((5, 10), (5, 10), (15, 5)),
    EmbeddedMul2Atom((1, 2), (1, 2), (1, 2)),
    EmbeddedMul2Atom((4, 8), (4, 8), (4, 8)),
  )


def verify_mul_gf2_4_mul2_network(
    atoms: Sequence[EmbeddedMul2Atom],
) -> tuple[bool, str]:
  atoms = tuple(atoms)
  for left in range(16):
    for right in range(16):
      actual = 0
      for atom in atoms:
        first = tuple(_parity(mask, left) for mask in atom.left_masks)
        second = tuple(
          _parity(mask, right) for mask in atom.right_masks
        )
        local = _mul_gf2_2(first, second)
        for index, value in enumerate(local):
          if value:
            actual ^= atom.output_masks[index]
      expected = _bits_to_integer(mul_gf2_4_bits(
        tuple((left >> index) & 1 for index in range(4)),
        tuple((right >> index) & 1 for index in range(4)),
      ))
      if actual != expected:
        return (
          False,
          f"network fails at ({left}, {right}): "
          f"got {actual}, expected {expected}",
        )
  return True, f"verified all 256 inputs using {len(atoms)} fused atoms"


def _trace(
    atoms: Sequence[EmbeddedMul2Atom],
) -> tuple[
    tuple[tuple[int, ...], ...],
    tuple[tuple[int, ...], ...],
    tuple[tuple[tuple[int, ...], ...], ...],
]:
  inputs = tuple(product((0, 1), repeat=8))
  outputs = tuple(
    tuple(mul_gf2_4_bits(row[:4], row[4:])) for row in inputs
  )
  atom_rows = []
  for atom in atoms:
    rows = []
    for bits in inputs:
      left = _bits_to_integer(bits[:4])
      right = _bits_to_integer(bits[4:])
      first = tuple(_parity(mask, left) for mask in atom.left_masks)
      second = tuple(
        _parity(mask, right) for mask in atom.right_masks
      )
      local = tuple(_mul_gf2_2(first, second))
      witnesses = tuple(
        _mul_gf2_2_gadget_witnesses(first, second, local)
      )
      rows.append(local + witnesses)
    atom_rows.append(tuple(rows))
  return inputs, outputs, tuple(atom_rows)


def score_mul_gf2_4_mul2_network(
    atoms: Sequence[EmbeddedMul2Atom],
) -> Mul2NetworkCost:
  atoms = tuple(atoms)
  verified, message = verify_mul_gf2_4_mul2_network(atoms)
  if not verified:
    raise ValueError(message)
  inputs, outputs, atom_rows = _trace(atoms)
  semantic = {
    _canonical_column(row[index] for row in inputs)
    for index in range(8)
  }
  semantic.update(
    _canonical_column(row[index] for row in outputs)
    for index in range(4)
  )
  columns = set(semantic)
  for rows in atom_rows:
    for index in range(4):
      columns.add(_canonical_column(row[index] for row in rows))
  atom_count = len(columns - semantic)

  for side in (0, 1):
    offset = 0 if side == 0 else 4
    masks = {
      mask
      for atom in atoms
      for mask in (
        atom.left_masks if side == 0 else atom.right_masks
      )
    }
    for mask in masks:
      support = tuple(
        offset + index for index in range(4) if (mask >> index) & 1
      )
      if len(support) == 1:
        continue
      quotients = tuple(
        sum(row[index] for index in support) // 2 for row in inputs
      )
      for position in range(max(quotients).bit_length()):
        columns.add(_canonical_column(
          (value >> position) & 1 for value in quotients
        ))
  input_count = len(columns - semantic) - atom_count

  before_output = len(columns - semantic)
  for output in range(4):
    quotients = []
    for row in range(len(inputs)):
      total = 0
      for atom, values in zip(atoms, atom_rows):
        for local in range(2):
          if (atom.output_masks[local] >> output) & 1:
            total += values[row][local]
      quotients.append((total - outputs[row][output]) // 2)
    if min(quotients) < 0:
      raise AssertionError("a valid output parity had a negative quotient")
    for position in range(max(quotients).bit_length()):
      columns.add(_canonical_column(
        (value >> position) & 1 for value in quotients
      ))
  output_count = len(columns - semantic) - before_output
  return Mul2NetworkCost(
    len(columns - semantic), atom_count, input_count, output_count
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
  form = column_forms[canonical]
  return (
    form if direct == canonical
    else _Affine(1, ()).plus(form.scaled(-1))
  )


def _add_mul2_atom(
    polynomial: _Polynomial,
    semantic: Sequence[_Affine],
    witnesses: Sequence[_Affine],
) -> None:
  coefficients = _MUL_GF2_2_COEFFICIENTS
  for form, coefficient in zip(semantic, coefficients[:6]):
    polynomial.add_affine(form, coefficient)
  position = 6
  for first in range(6):
    for second in range(first + 1, 6):
      polynomial.add_product(
        semantic[first], semantic[second], coefficients[position]
      )
      position += 1
  for witness in witnesses:
    for form in semantic:
      polynomial.add_product(form, witness, coefficients[position])
      position += 1
  for witness, coefficient in zip(
      witnesses, coefficients[position:position + 2]
  ):
    polynomial.add_affine(witness, coefficient)
  position += 2
  polynomial.add_product(
    witnesses[0], witnesses[1], coefficients[position]
  )
  position += 1
  polynomial.add_constant(coefficients[position])


def compile_mul_gf2_4_mul2_network_qubo(
    atoms: Sequence[EmbeddedMul2Atom],
) -> Mul2NetworkQubo:
  """Compile a fused-atom network with global truth-column sharing."""

  atoms = tuple(atoms)
  verified, message = verify_mul_gf2_4_mul2_network(atoms)
  if not verified:
    raise ValueError(message)
  inputs, expected_outputs, atom_rows = _trace(atoms)
  semantic_names = (
    tuple(f"x{index}" for index in range(8))
    + tuple(f"y{index}" for index in range(4))
  )
  column_forms: dict[TruthColumn, _Affine] = {}
  auxiliary_columns: dict[str, TruthColumn] = {}
  for index, name in enumerate(semantic_names):
    column = (
      tuple(row[index] for row in inputs) if index < 8
      else tuple(row[index - 8] for row in expected_outputs)
    )
    canonical = _canonical_column(column)
    form = _Affine.variable(name)
    column_forms[canonical] = (
      form if column == canonical
      else _Affine(1, ()).plus(form.scaled(-1))
    )

  atom_polynomial = _Polynomial()
  ranges = _Polynomial()
  output_polynomial = _Polynomial()
  parity_cache: dict[tuple[int, int], _Affine] = {}

  def parity_form(side: int, mask: int) -> _Affine:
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
      sum(row[index] for index in support) & 1 for row in inputs
    )
    quotient_values = tuple(
      (sum(row[index] for index in support) - parity) // 2
      for row, parity in zip(inputs, parity_values)
    )
    result = _Affine.from_terms({
      f"x{index}": 1 for index in support
    })
    for position in range(max(quotient_values).bit_length()):
      quotient = _column_form(
        tuple((value >> position) & 1 for value in quotient_values),
        prefix="input_q",
        column_forms=column_forms,
        auxiliary_columns=auxiliary_columns,
      )
      result = result.plus(quotient.scaled(-2 * (1 << position)))
    ranges.add_square(result)
    ranges.add_affine(result, -1)
    parity_cache[key] = result
    return result

  output_forms: dict[str, _Affine] = {}
  trace_assignments = []
  for bits, outputs in zip(inputs, expected_outputs):
    assignment = {f"x{index}": bits[index] for index in range(8)}
    assignment.update({
      f"y{index}": outputs[index] for index in range(4)
    })
    trace_assignments.append(assignment)

  for atom_index, (atom, rows) in enumerate(zip(atoms, atom_rows)):
    input_forms = tuple(
      parity_form(0, mask) for mask in atom.left_masks
    ) + tuple(
      parity_form(1, mask) for mask in atom.right_masks
    )
    local_outputs = []
    witnesses = []
    for local in range(2):
      label = f"w{atom_index}_{local}"
      column = tuple(row[local] for row in rows)
      output_forms[label] = _column_form(
        column,
        prefix="atom",
        column_forms=column_forms,
        auxiliary_columns=auxiliary_columns,
      )
      local_outputs.append(output_forms[label])
      for assignment, value in zip(trace_assignments, column):
        assignment[label] = value
    for local in range(2):
      witnesses.append(_column_form(
        tuple(row[2 + local] for row in rows),
        prefix="atom",
        column_forms=column_forms,
        auxiliary_columns=auxiliary_columns,
      ))
    _add_mul2_atom(
      atom_polynomial,
      input_forms + tuple(local_outputs),
      witnesses,
    )

  equation_supports = tuple(
    tuple(
      f"w{atom_index}_{local}"
      for atom_index, atom in enumerate(atoms)
      for local in range(2)
      if (atom.output_masks[local] >> output) & 1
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
        output_forms[label] if label in output_forms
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
    output_polynomial.add_square(difference)

  atom_bound = atom_polynomial.absolute_bound()
  dominance = atom_bound // 2 + 1 if parity_cache else 0
  total = atom_polynomial.copy()
  total.add_polynomial(output_polynomial)
  if dominance:
    total.add_polynomial(ranges, dominance)
  auxiliary_names = tuple(sorted(auxiliary_columns))
  return Mul2NetworkQubo(
    atoms,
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
    optimized.bases_checked,
  )


def verify_mul_gf2_4_mul2_network_qubo(
    encoding: Mul2NetworkQubo,
) -> tuple[bool, str]:
  verified, message = verify_mul_gf2_4_mul2_network(encoding.atoms)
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
      return False, f"the satisfying trace {inputs} is not zero"
  return (
    True,
    "verified all 256 satisfying traces; exact MUL_GF2_2 atoms, output "
    "parity squares, and the integer range/dominance lemma prove the "
    "projected zero set",
  )


def search_mul_gf2_4_mul2_networks(
    *,
    atom_count: int = 3,
    maximum_models: int = 1,
    maximum_input_quotients: int | None = None,
    symmetry_break_atoms: bool = True,
) -> Mul2NetworkSearchResult:
  """Enumerate fused-atom tensor decompositions with native XOR-SAT."""

  if atom_count <= 0 or maximum_models <= 0:
    raise ValueError("atom_count and maximum_models must be positive")
  if (
      maximum_input_quotients is not None
      and maximum_input_quotients < 0
  ):
    raise ValueError("maximum_input_quotients must be nonnegative")
  try:
    from pycryptosat import Solver
  except ImportError as error:
    return Mul2NetworkSearchResult(
      "unavailable", (), 0.0, 0, 0, 0, str(error)
    )

  solver = Solver(threads=1)
  next_variable = 0
  clause_count = 0
  xor_count = 0

  def new_variable() -> int:
    nonlocal next_variable
    next_variable += 1
    return next_variable

  def add_clause(clause: Sequence[int]) -> None:
    nonlocal clause_count
    solver.add_clause(list(clause))
    clause_count += 1

  def add_and(output: int, first: int, second: int) -> None:
    add_clause((-output, first))
    add_clause((-output, second))
    add_clause((output, -first, -second))

  def add_xor(variables: Sequence[int], expected: bool) -> None:
    nonlocal xor_count
    solver.add_xor_clause(list(variables), expected)
    xor_count += 1

  def add_unequal(first: Sequence[int], second: Sequence[int]) -> None:
    differences = []
    for left, right in zip(first, second):
      difference = new_variable()
      add_xor((difference, left, right), False)
      differences.append(difference)
    add_clause(differences)

  def add_lexicographic_leq(
      first: Sequence[int], second: Sequence[int]
  ) -> None:
    """Add ``first <= second`` for equal-width MSB-first bit vectors."""

    if len(first) != len(second):
      raise ValueError("lexicographic vectors have different widths")
    prefix_equal = None
    for left, right in zip(first, second):
      if prefix_equal is None:
        add_clause((-left, right))
      else:
        add_clause((-prefix_equal, -left, right))
      equal = new_variable()
      add_clause((-equal, -left, right))
      add_clause((-equal, left, -right))
      add_clause((equal, left, right))
      add_clause((equal, -left, -right))
      if prefix_equal is None:
        prefix_equal = equal
      else:
        updated = new_variable()
        add_clause((-updated, prefix_equal))
        add_clause((-updated, equal))
        add_clause((updated, -prefix_equal, -equal))
        prefix_equal = updated

  slots = []
  for _ in range(atom_count):
    left = tuple(
      tuple(new_variable() for _ in range(4)) for _ in range(2)
    )
    right = tuple(
      tuple(new_variable() for _ in range(4)) for _ in range(2)
    )
    output = tuple(
      tuple(new_variable() for _ in range(4)) for _ in range(2)
    )
    for rows in (left, right, output):
      add_clause(rows[0])
      add_clause(rows[1])
      add_unequal(rows[0], rows[1])
    contributions = {}
    for first in range(4):
      for second in range(4):
        products = []
        for left_row, right_row in (
            (1, 1), (1, 0), (0, 1), (0, 0)
        ):
          value = new_variable()
          add_and(
            value,
            left[left_row][first],
            right[right_row][second],
          )
          products.append(value)
        local_first = new_variable()
        local_second = new_variable()
        add_xor((local_first, *products[:3]), False)
        add_xor((
          local_second, products[1], products[2], products[3]
        ), False)
        for out in range(4):
          first_contribution = new_variable()
          second_contribution = new_variable()
          add_and(
            first_contribution, local_first, output[0][out]
          )
          add_and(
            second_contribution, local_second, output[1][out]
          )
          contributions[first, second, out] = (
            first_contribution, second_contribution
          )
    slots.append((left, right, output, contributions))

  if symmetry_break_atoms and atom_count > 1:
    descriptors = []
    for left, right, output, _contributions in slots:
      descriptors.append(tuple(
        row[index]
        for rows in (left, right, output)
        for row in rows
        for index in reversed(range(4))
      ))
    for first, second in zip(descriptors, descriptors[1:]):
      add_lexicographic_leq(first, second)

  if maximum_input_quotients is not None:
    from pysat.card import CardEnc, EncType

    weighted_used = []
    for side in (0, 1):
      rows = tuple(
        row for slot in slots for row in slot[side]
      )
      selectors = []
      for row in rows:
        choices = []
        for mask in range(1, 16):
          selected = new_variable()
          choices.append(selected)
          for index, bit in enumerate(row):
            add_clause((
              -selected,
              bit if (mask >> index) & 1 else -bit,
            ))
          add_clause((
            selected,
            *(
              -bit if (mask >> index) & 1 else bit
              for index, bit in enumerate(row)
            ),
          ))
        selectors.append(tuple(choices))
      for mask in range(1, 16):
        used = new_variable()
        mask_selectors = tuple(
          choices[mask - 1] for choices in selectors
        )
        for selected in mask_selectors:
          add_clause((-selected, used))
        add_clause((-used, *mask_selectors))
        cost = (mask.bit_count() // 2).bit_length()
        if cost:
          weighted_used.append(used)
        if cost == 2:
          duplicate = new_variable()
          add_clause((-duplicate, used))
          add_clause((duplicate, -used))
          weighted_used.append(duplicate)
    cardinality = CardEnc.atmost(
      lits=weighted_used,
      bound=maximum_input_quotients,
      top_id=next_variable,
      encoding=EncType.seqcounter,
    )
    next_variable = max(next_variable, cardinality.nv)
    for clause in cardinality.clauses:
      add_clause(clause)

  for out in range(4):
    for first in range(4):
      for second in range(4):
        left = tuple(int(index == first) for index in range(4))
        right = tuple(int(index == second) for index in range(4))
        expected = bool(mul_gf2_4_bits(left, right)[out])
        add_xor(tuple(
          contribution
          for slot in slots
          for contribution in slot[3][first, second, out]
        ), expected)

  started = monotonic()
  networks = []
  while len(networks) < maximum_models:
    satisfiable, assignment = solver.solve()
    if not satisfiable:
      break
    atoms = []
    descriptor = []
    for left, right, output, _contributions in slots:
      def masks(rows):
        return tuple(
          sum(
            1 << index for index, variable in enumerate(row)
            if assignment[variable]
          )
          for row in rows
        )

      atoms.append(EmbeddedMul2Atom(
        masks(left), masks(right), masks(output)
      ))
      descriptor.extend(
        variable
        for rows in (left, right, output)
        for row in rows for variable in row
      )
    verified, message = verify_mul_gf2_4_mul2_network(atoms)
    if not verified:
      raise AssertionError(f"SAT returned a bad atom network: {message}")
    networks.append(tuple(atoms))
    add_clause(tuple(
      -variable if assignment[variable] else variable
      for variable in descriptor
    ))

  status = "sat" if networks else "unsat"
  return Mul2NetworkSearchResult(
    status,
    tuple(networks),
    monotonic() - started,
    next_variable,
    clause_count,
    xor_count,
    (
      f"found {len(networks)} verified fused-atom network(s)"
      if networks else
      (
        f"no {atom_count}-atom network satisfies input quotient cap "
        f"{maximum_input_quotients}"
        if maximum_input_quotients is not None else
        f"no {atom_count}-atom network exists"
      )
    ),
  )

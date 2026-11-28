"""Solver-free QUBO compilation for tower-field inverse and AES S-box.

The public AES construction is a circuit over two exact QUBO atoms and XOR:

* multiplication in ``GF(2^2)`` (six semantic bits, two witnesses);
* inversion in ``GF(2^4)`` (eight semantic bits, one witness);
* the recursive tower identities implemented in :mod:`sat_qubo.aes_qubo`.

An ordinary gate compiler materializes every XOR output.  This module removes
those wires.  If the Boolean value of an XOR expression is ``u``, introduce a
binary quotient ``q`` and use the affine integer expression

``u = sum(inputs) - 2*q``.

The expression is a Boolean XOR exactly when ``u*(u - 1) == 0``.  Both the
range penalty and every QUBO atom remain quadratic after substitution.
Away from the Boolean slice an atom polynomial need not stay nonnegative, so
the sum of range penalties is multiplied by a rigorously sufficient dominance
weight.  This yields a fully explicit, solver-free ideal QUBO.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import product
from typing import Mapping, Sequence

from .gf2_inversion_qubo import (
  _modinv_gf2_4_bits,
  _mul_gf2_2,
  _mul_gf2_2_gadget_witnesses,
  modinv_gf2_4_auxiliary_bit,
  modinv_gf2_4_qubo,
  modinv_gf2_8_permutation,
  mul_gf2_4_bits,
  verify_gf2_inversion_qubo,
)


__all__ = [
  "GF2CircuitQubo",
  "GF2MultiplicationCircuitQubo",
  "aes_sbox_eliminated_xor_qubo",
  "aes_sbox_permutation",
  "mul_gf2_4_composed_qubo",
  "modinv_gf2_8_eliminated_xor_qubo",
  "verify_aes_sbox_eliminated_xor_qubo",
  "verify_modinv_gf2_8_eliminated_xor_qubo",
]


# Legacy coefficient order for the exact GF(2^2) multiplication atom:
# six semantic linears, their pairs, hidden-major semantic/hidden pairs,
# two hidden linears, the hidden pair, and the constant.
_MUL_GF2_2_COEFFICIENTS = (
  4, 0, 0, 0, 3, 17,
  -4, 0, -3, -4, 6,
  1, 4, 2, -7,
  0, -2, -10,
  2, -5,
  -4,
  8, -7, 11, -7, -8, 0,
  -15, 13, 5, 9, 10, -18,
  11, 11,
  -17,
  0,
)

# AES basis maps in the little-endian convention of ``aes_qubo.newbasis``.
# The input and output maps below use the second Frobenius-twisted
# isomorphism.  Exhausting all eight field isomorphisms proves that it has the
# smallest quotient count within this fixed recursive tower architecture.
_AES_TOWER_INPUT_FROBENIUS_2 = (
  0x15, 0x74, 0x07, 0x9A, 0x35, 0x17, 0x48, 0xFF,
)
_AES_TOWER_OUTPUT_FROBENIUS_2 = (
  0x2A, 0x89, 0x77, 0x9F, 0xB7, 0xA6, 0xF3, 0xB6,
)
_AES_AFFINE_CONSTANT = 0x63
_AES_OUTPUT_BASIS = (
  (0x08, 0, "s4"),
  (0x09, 1, None),
  (0x14, 0, "s5"),
  (0x22, 0, "s6"),
  (0x29, 0, "s7"),
  (0x40, 1, None),
  (0x46, 0, "s6"),
  (0xA8, 1, None),
)


@dataclass(frozen=True)
class _Affine:
  constant: int
  terms: tuple[tuple[str, int], ...]

  @staticmethod
  def variable(name: str) -> "_Affine":
    return _Affine(0, ((name, 1),))

  @staticmethod
  def from_terms(
      terms: Mapping[str, int],
      constant: int = 0,
  ) -> "_Affine":
    return _Affine(
      int(constant),
      tuple(sorted(
        ((name, int(value)) for name, value in terms.items() if value),
        key=lambda item: item[0],
      )),
    )

  def scaled(self, coefficient: int) -> "_Affine":
    return _Affine(
      self.constant * coefficient,
      tuple((name, value * coefficient) for name, value in self.terms),
    )

  def plus(self, other: "_Affine") -> "_Affine":
    terms = dict(self.terms)
    for name, value in other.terms:
      terms[name] = terms.get(name, 0) + value
    return _Affine.from_terms(terms, self.constant + other.constant)

  def evaluate(self, values: Mapping[str, int | bool]) -> int:
    return self.constant + sum(
      coefficient * int(values[name]) for name, coefficient in self.terms
    )


class _Polynomial:
  """Sparse quadratic over Boolean physical variables."""

  def __init__(self) -> None:
    self.constant = 0
    self.terms: dict[tuple[str, str], int] = {}

  def copy(self) -> "_Polynomial":
    result = _Polynomial()
    result.constant = self.constant
    result.terms = dict(self.terms)
    return result

  def add_constant(self, value: int) -> None:
    self.constant += int(value)

  def add_term(self, first: str, second: str, value: int) -> None:
    if not value:
      return
    edge = tuple(sorted((first, second)))
    self.terms[edge] = self.terms.get(edge, 0) + int(value)
    if not self.terms[edge]:
      del self.terms[edge]

  def add_affine(self, form: _Affine, coefficient: int = 1) -> None:
    self.add_constant(coefficient * form.constant)
    for name, value in form.terms:
      self.add_term(name, name, coefficient * value)

  def add_product(
      self,
      first: _Affine,
      second: _Affine,
      coefficient: int = 1,
  ) -> None:
    self.add_constant(coefficient * first.constant * second.constant)
    for name, value in first.terms:
      self.add_term(
        name, name, coefficient * value * second.constant
      )
    for name, value in second.terms:
      self.add_term(
        name, name, coefficient * value * first.constant
      )
    for first_name, first_value in first.terms:
      for second_name, second_value in second.terms:
        self.add_term(
          first_name,
          second_name,
          coefficient * first_value * second_value,
        )

  def add_square(self, form: _Affine, coefficient: int = 1) -> None:
    self.add_product(form, form, coefficient)

  def add_polynomial(self, other: "_Polynomial", coefficient: int = 1) -> None:
    self.add_constant(coefficient * other.constant)
    for (first, second), value in other.terms.items():
      self.add_term(first, second, coefficient * value)

  def absolute_bound(self) -> int:
    return abs(self.constant) + sum(abs(value) for value in self.terms.values())

  def evaluate(self, values: Mapping[str, int | bool]) -> int:
    return self.constant + sum(
      coefficient * int(values[first]) * int(values[second])
      for (first, second), coefficient in self.terms.items()
    )


@dataclass(frozen=True)
class _XorOperation:
  support: tuple[str, ...]
  quotient_variables: tuple[str, ...]
  value: _Affine


@dataclass(frozen=True)
class _Mul2Operation:
  inputs: tuple[_Affine, ...]
  outputs: tuple[str, str]
  witnesses: tuple[str, str]


@dataclass(frozen=True)
class _Inv4Operation:
  inputs: tuple[_Affine, ...]
  outputs: tuple[str, ...]
  witness: str


@dataclass(frozen=True)
class _OutputOperation:
  support: tuple[str, ...]
  output: str
  quotient_variables: tuple[str, ...]


@dataclass(frozen=True)
class _BasisOutputOperation:
  source_mask: int
  support: tuple[str, ...]
  constant: int
  pivot: str | None
  quotient_variables: tuple[str, ...]


@dataclass(frozen=True)
class GF2CircuitQubo:
  """Sparse exact QUBO and a deterministic satisfying-witness evaluator."""

  constant: int
  terms: tuple[tuple[str, str, int], ...]
  semantic_variables: tuple[str, ...]
  auxiliary_variables: tuple[str, ...]
  range_penalty_weight: int
  atom_absolute_bound: int
  xor_operations: tuple[_XorOperation, ...]
  mul2_operations: tuple[_Mul2Operation, ...]
  inv4_operation: _Inv4Operation
  output_operations: tuple[_OutputOperation, ...]
  semantic_permutation: tuple[int, ...] = ()
  basis_output_operations: tuple[_BasisOutputOperation, ...] = ()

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
      raise ValueError("GF(2^8) inversion needs eight input bits")
    integer = 0
    for bit in input_bits:
      integer = (integer << 1) | int(bit)
    permutation = (
      self.semantic_permutation
      if self.semantic_permutation
      else modinv_gf2_8_permutation()
    )
    output_integer = permutation[integer]
    output_bits = tuple(
      (output_integer >> shift) & 1 for shift in reversed(range(8))
    )
    values = {
      name: int(value)
      for name, value in zip(
        self.semantic_variables,
        tuple(map(int, input_bits)) + output_bits,
      )
    }

    pending_xors = list(self.xor_operations)
    pending_muls = list(self.mul2_operations)
    inv_done = False
    while pending_xors or pending_muls or not inv_done:
      progressed = False
      for operation in tuple(pending_xors):
        if not all(name in values for name in operation.support):
          continue
        total = sum(values[name] for name in operation.support)
        parity = total & 1
        quotient = (total - parity) // 2
        for position, name in enumerate(operation.quotient_variables):
          values[name] = (quotient >> position) & 1
        if operation.value.evaluate(values) != parity:
          raise AssertionError("XOR affine elimination evaluated incorrectly")
        pending_xors.remove(operation)
        progressed = True
      for operation in tuple(pending_muls):
        names = {
          name for form in operation.inputs
          for name, _ in form.terms
        }
        if not names.issubset(values):
          continue
        left = tuple(form.evaluate(values) for form in operation.inputs[:2])
        right = tuple(form.evaluate(values) for form in operation.inputs[2:])
        product = _mul_gf2_2(left, right)
        values.update(zip(operation.outputs, product))
        values.update(zip(
          operation.witnesses,
          _mul_gf2_2_gadget_witnesses(left, right, product),
        ))
        pending_muls.remove(operation)
        progressed = True
      if not inv_done:
        names = {
          name for form in self.inv4_operation.inputs
          for name, _ in form.terms
        }
        if names.issubset(values):
          inv_input = tuple(
            form.evaluate(values) for form in self.inv4_operation.inputs
          )
          inv_output = tuple(_modinv_gf2_4_bits(inv_input))
          values.update(zip(self.inv4_operation.outputs, inv_output))
          values[self.inv4_operation.witness] = modinv_gf2_4_auxiliary_bit(
            inv_input + inv_output
          )
          inv_done = True
          progressed = True
      if not progressed:
        raise AssertionError("the tower witness operation graph is cyclic")

    for operation in self.output_operations:
      total = sum(values[name] for name in operation.support)
      difference = total - values[operation.output]
      if difference < 0 or difference & 1:
        raise AssertionError("the tower circuit produced a wrong output bit")
      quotient = difference // 2
      for position, name in enumerate(operation.quotient_variables):
        values[name] = (quotient >> position) & 1
    for operation in self.basis_output_operations:
      if operation.constant:
        difference = (
          sum(values[name] for name in operation.support) - 1
        )
      else:
        if operation.pivot is None:
          raise AssertionError("an even parity equation needs a pivot")
        difference = (
          sum(
            values[name]
            for name in operation.support
            if name != operation.pivot
          )
          - values[operation.pivot]
        )
      if difference < 0 or difference & 1:
        raise AssertionError("an output-basis parity equation is false")
      quotient = difference // 2
      if quotient >= 1 << len(operation.quotient_variables):
        raise AssertionError("an output-basis quotient does not fit")
      for position, name in enumerate(operation.quotient_variables):
        values[name] = (quotient >> position) & 1
    missing = set(self.semantic_variables + self.auxiliary_variables) - values.keys()
    if missing:
      raise AssertionError(f"missing satisfying values: {sorted(missing)}")
    return values


@dataclass(frozen=True)
class GF2MultiplicationCircuitQubo:
  """Exact direct QUBO obtained from three composed ``GF(2^2)`` atoms."""

  constant: int
  terms: tuple[tuple[str, str, int], ...]
  semantic_variables: tuple[str, ...]
  auxiliary_variables: tuple[str, ...]
  range_penalty_weight: int
  atom_absolute_bound: int
  xor_operations: tuple[_XorOperation, ...]
  mul2_operations: tuple[_Mul2Operation, ...]
  output_operations: tuple[_OutputOperation, ...]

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

  def coefficient_vector(self) -> tuple[int, ...]:
    """Return constant, linears, then lexicographic-pair coefficients."""

    names = self.semantic_variables + self.auxiliary_variables
    terms = {
      (first, second): value for first, second, value in self.terms
    }
    result = [self.constant]
    result.extend(terms.get((name, name), 0) for name in names)
    result.extend(
      terms.get(tuple(sorted((names[first], names[second]))), 0)
      for first in range(len(names))
      for second in range(first + 1, len(names))
    )
    return tuple(result)

  def satisfying_assignment(
      self,
      input_bits: Sequence[int | bool],
  ) -> dict[str, int]:
    if len(input_bits) != 8:
      raise ValueError("GF(2^4) multiplication needs eight input bits")
    first = tuple(map(int, input_bits[:4]))
    second = tuple(map(int, input_bits[4:]))
    output = tuple(mul_gf2_4_bits(first, second))
    values = dict(zip(
      self.semantic_variables,
      (*first, *second, *output),
    ))
    pending_xors = list(self.xor_operations)
    pending_muls = list(self.mul2_operations)
    while pending_xors or pending_muls:
      progressed = False
      for operation in tuple(pending_xors):
        if not all(name in values for name in operation.support):
          continue
        total = sum(values[name] for name in operation.support)
        parity = total & 1
        quotient = (total - parity) // 2
        for position, name in enumerate(operation.quotient_variables):
          values[name] = (quotient >> position) & 1
        if operation.value.evaluate(values) != parity:
          raise AssertionError("a multiplication XOR value is incorrect")
        pending_xors.remove(operation)
        progressed = True
      for operation in tuple(pending_muls):
        names = {
          name for form in operation.inputs
          for name, _ in form.terms
        }
        if not names.issubset(values):
          continue
        left = tuple(form.evaluate(values) for form in operation.inputs[:2])
        right = tuple(form.evaluate(values) for form in operation.inputs[2:])
        product_bits = _mul_gf2_2(left, right)
        values.update(zip(operation.outputs, product_bits))
        values.update(zip(
          operation.witnesses,
          _mul_gf2_2_gadget_witnesses(left, right, product_bits),
        ))
        pending_muls.remove(operation)
        progressed = True
      if not progressed:
        raise AssertionError("the multiplication operation graph is cyclic")
    for operation in self.output_operations:
      total = sum(values[name] for name in operation.support)
      difference = total - values[operation.output]
      if difference < 0 or difference & 1:
        raise AssertionError("a multiplication output parity is incorrect")
      quotient = difference // 2
      for position, name in enumerate(operation.quotient_variables):
        values[name] = (quotient >> position) & 1
    missing = (
      set(self.semantic_variables + self.auxiliary_variables) - values.keys()
    )
    if missing:
      raise AssertionError(f"missing multiplication values: {sorted(missing)}")
    return values


class _Builder:
  def __init__(self) -> None:
    self.atom = _Polynomial()
    self.range = _Polynomial()
    self.output = _Polynomial()
    self.xor_cache: dict[frozenset[str], _Affine] = {}
    self.xor_operations: list[_XorOperation] = []
    self.mul2_operations: list[_Mul2Operation] = []
    self.output_operations: list[_OutputOperation] = []
    self.basis_output_operations: list[_BasisOutputOperation] = []
    self.physical_variables: set[str] = set()
    self._counter = 0

  def new_variables(self, prefix: str, count: int) -> tuple[str, ...]:
    result = tuple(
      f"{prefix}_{self._counter + offset}" for offset in range(count)
    )
    self._counter += count
    self.physical_variables.update(result)
    return result

  @staticmethod
  def xor(*supports: frozenset[str]) -> frozenset[str]:
    result: set[str] = set()
    for support in supports:
      result.symmetric_difference_update(support)
    return frozenset(result)

  def materialize(self, support: frozenset[str]) -> _Affine:
    if not support:
      return _Affine(0, ())
    if len(support) == 1:
      return _Affine.variable(next(iter(support)))
    if support in self.xor_cache:
      return self.xor_cache[support]
    maximum_quotient = len(support) // 2
    width = maximum_quotient.bit_length()
    quotient = self.new_variables("xor_q", width)
    terms = {name: 1 for name in support}
    for position, name in enumerate(quotient):
      terms[name] = -2 * (1 << position)
    value = _Affine.from_terms(terms)
    self.range.add_square(value)
    self.range.add_affine(value, -1)
    operation = _XorOperation(
      tuple(sorted(support)), quotient, value
    )
    self.xor_operations.append(operation)
    self.xor_cache[support] = value
    return value

  def _add_mul2_atom(
      self,
      semantic: Sequence[_Affine],
      witnesses: Sequence[_Affine],
  ) -> None:
    coefficients = _MUL_GF2_2_COEFFICIENTS
    for form, coefficient in zip(semantic, coefficients[:6]):
      self.atom.add_affine(form, coefficient)
    position = 6
    for first in range(6):
      for second in range(first + 1, 6):
        self.atom.add_product(
          semantic[first], semantic[second], coefficients[position]
        )
        position += 1
    for witness in witnesses:
      for form in semantic:
        self.atom.add_product(form, witness, coefficients[position])
        position += 1
    for witness, coefficient in zip(witnesses, coefficients[position:position + 2]):
      self.atom.add_affine(witness, coefficient)
    position += 2
    self.atom.add_product(witnesses[0], witnesses[1], coefficients[position])
    position += 1
    self.atom.add_constant(coefficients[position])

  def mul2(
      self,
      first: Sequence[frozenset[str]],
      second: Sequence[frozenset[str]],
  ) -> tuple[frozenset[str], frozenset[str]]:
    left_forms = tuple(self.materialize(value) for value in first)
    right_forms = tuple(self.materialize(value) for value in second)
    outputs = self.new_variables("mul2_out", 2)
    witnesses = self.new_variables("mul2_aux", 2)
    output_forms = tuple(_Affine.variable(name) for name in outputs)
    witness_forms = tuple(_Affine.variable(name) for name in witnesses)
    self._add_mul2_atom(
      left_forms + right_forms + output_forms,
      witness_forms,
    )
    operation = _Mul2Operation(
      left_forms + right_forms,
      outputs,
      witnesses,
    )
    self.mul2_operations.append(operation)
    return tuple(frozenset((name,)) for name in outputs)  # type: ignore[return-value]

  def mul4(
      self,
      first: Sequence[frozenset[str]],
      second: Sequence[frozenset[str]],
  ) -> tuple[frozenset[str], ...]:
    mixed = self.mul2(
      tuple(self.xor(first[index + 2], first[index]) for index in range(2)),
      tuple(self.xor(second[index + 2], second[index]) for index in range(2)),
    )
    low = self.mul2(first[:2], second[:2])
    high = self.mul2(first[2:], second[2:])
    return (
      self.xor(low[0], mixed[1], mixed[0]),
      self.xor(low[1], mixed[0]),
      self.xor(high[0], mixed[1], mixed[0]),
      self.xor(high[1], mixed[0]),
    )

  def inv4(
      self,
      inputs: Sequence[frozenset[str]],
  ) -> tuple[tuple[frozenset[str], ...], _Inv4Operation]:
    input_forms = tuple(self.materialize(value) for value in inputs)
    outputs = self.new_variables("inv4_out", 4)
    witness = self.new_variables("inv4_aux", 1)[0]
    forms = input_forms + tuple(_Affine.variable(name) for name in outputs)
    forms += (_Affine.variable(witness),)
    coefficients = modinv_gf2_4_qubo().coefficients
    self.atom.add_constant(coefficients[0])
    for form, coefficient in zip(forms, coefficients[1:1 + len(forms)]):
      self.atom.add_affine(form, coefficient)
    position = 1 + len(forms)
    for first in range(len(forms)):
      for second in range(first + 1, len(forms)):
        self.atom.add_product(
          forms[first], forms[second], coefficients[position]
        )
        position += 1
    operation = _Inv4Operation(input_forms, outputs, witness)
    return tuple(frozenset((name,)) for name in outputs), operation

  def constrain_output(self, support: frozenset[str], output: str) -> None:
    maximum_quotient = len(support) // 2
    quotient = self.new_variables(
      "output_q", maximum_quotient.bit_length()
    )
    terms = {name: 1 for name in support}
    terms[output] = terms.get(output, 0) - 1
    for position, name in enumerate(quotient):
      terms[name] = -2 * (1 << position)
    difference = _Affine.from_terms(terms)
    self.output.add_square(difference)
    self.output_operations.append(_OutputOperation(
      tuple(sorted(support)), output, quotient
    ))

  def constrain_parity_equation(
      self,
      support: frozenset[str],
      *,
      source_mask: int,
      constant: int,
      pivot: str | None,
      quotient_width: int,
  ) -> None:
    """Add one oriented integer square for an XOR parity equation."""

    if constant not in (0, 1):
      raise ValueError("a parity constant must be Boolean")
    if constant == 0 and (pivot is None or pivot not in support):
      raise ValueError("an even parity equation needs a support pivot")
    if constant == 1 and pivot is not None:
      raise ValueError("an odd parity equation does not use a pivot")
    quotient = self.new_variables("output_basis_q", quotient_width)
    if constant:
      terms = {name: 1 for name in support}
      affine_constant = -1
    else:
      terms = {
        name: (-1 if name == pivot else 1) for name in support
      }
      affine_constant = 0
    for position, name in enumerate(quotient):
      terms[name] = -2 * (1 << position)
    difference = _Affine.from_terms(terms, affine_constant)
    self.output.add_square(difference)
    self.basis_output_operations.append(_BasisOutputOperation(
      source_mask,
      tuple(sorted(support)),
      constant,
      pivot,
      quotient,
    ))


def _basis_supports(
    inputs: Sequence[frozenset[str]],
    columns: Sequence[int],
) -> tuple[frozenset[str], ...]:
  """Apply the reference AES basis map to little-endian coordinates."""

  if len(inputs) != 8 or len(columns) != 8:
    raise ValueError("an AES basis map needs eight inputs and columns")
  outputs: list[set[str]] = [set() for _ in range(8)]
  for index, support in enumerate(inputs):
    column = columns[7 - index]
    for output in range(8):
      if (column >> output) & 1:
        outputs[output].symmetric_difference_update(support)
  return tuple(frozenset(output) for output in outputs)


def _linear_basis_value(value: int, columns: Sequence[int]) -> int:
  result = 0
  for index in range(8):
    if (value >> index) & 1:
      result ^= columns[7 - index]
  return result


def _reverse_byte(value: int) -> int:
  return int(f"{value:08b}"[::-1], 2)


def _build_modinv_gf2_8_tower(
    builder: _Builder,
    inputs: Sequence[frozenset[str]],
) -> tuple[tuple[frozenset[str], ...], _Inv4Operation]:
  """Build the shared recursive inverse and return its output supports."""

  product = builder.mul4(inputs[4:], inputs[:4])
  difference = tuple(
    builder.xor(inputs[index + 4], inputs[index]) for index in range(4)
  )
  square_scaled = (
    difference[0],
    builder.xor(difference[0], difference[1]),
    builder.xor(difference[3], difference[1]),
    builder.xor(difference[2], difference[0]),
  )
  inverse_input = tuple(
    builder.xor(value, product[index])
    for index, value in enumerate(square_scaled)
  )
  inverse, inv_operation = builder.inv4(inverse_input)
  first_output = builder.mul4(inverse, inputs[4:])
  second_output = builder.mul4(inverse, inputs[:4])
  return first_output + second_output, inv_operation


def mul_gf2_4_composed_qubo() -> GF2MultiplicationCircuitQubo:
  """Return the exact 20-auxiliary recursive multiplication QUBO."""

  builder = _Builder()
  input_names = tuple(f"x{index}" for index in range(8))
  output_names = tuple(f"y{index}" for index in range(4))
  semantic = input_names + output_names
  builder.physical_variables.update(semantic)
  inputs = tuple(frozenset((name,)) for name in input_names)
  product_bits = builder.mul4(inputs[:4], inputs[4:])
  for support, output in zip(product_bits, output_names):
    builder.constrain_output(support, output)

  atom_bound = builder.atom.absolute_bound()
  dominance = atom_bound // 2 + 1
  total = builder.atom.copy()
  total.add_polynomial(builder.output)
  total.add_polynomial(builder.range, dominance)
  auxiliary = tuple(sorted(
    builder.physical_variables - set(semantic)
  ))
  result = GF2MultiplicationCircuitQubo(
    total.constant,
    tuple(
      (first, second, coefficient)
      for (first, second), coefficient in sorted(total.terms.items())
    ),
    semantic,
    auxiliary,
    dominance,
    atom_bound,
    tuple(builder.xor_operations),
    tuple(builder.mul2_operations),
    tuple(builder.output_operations),
  )
  if result.auxiliary_count != 20:
    raise AssertionError(
      f"expected 20 multiplication auxiliaries, got {result.auxiliary_count}"
    )
  return result


def modinv_gf2_8_eliminated_xor_qubo() -> GF2CircuitQubo:
  """Return the exact 63-auxiliary tower inverse QUBO.

  The construction uses no SAT, LP, or ILP.  Its auxiliary count consists of
  22 atomic output wires, 19 checked-in gadget witnesses, and 22 binary
  quotient bits for the globally flattened XOR system.
  """

  builder = _Builder()
  input_names = tuple(f"x{index}" for index in range(8))
  output_names = tuple(f"y{index}" for index in range(8))
  builder.physical_variables.update(input_names + output_names)
  inputs = tuple(frozenset((name,)) for name in input_names)
  inverse_outputs, inv_operation = _build_modinv_gf2_8_tower(
    builder, inputs
  )
  for support, name in zip(inverse_outputs, output_names):
    builder.constrain_output(support, name)

  atom_bound = builder.atom.absolute_bound()
  dominance = atom_bound // 2 + 1
  total = builder.atom.copy()
  total.add_polynomial(builder.output)
  total.add_polynomial(builder.range, dominance)
  semantic = input_names + output_names
  auxiliary = tuple(sorted(
    builder.physical_variables - set(semantic)
  ))
  result = GF2CircuitQubo(
    total.constant,
    tuple(
      (first, second, coefficient)
      for (first, second), coefficient in sorted(total.terms.items())
    ),
    semantic,
    auxiliary,
    dominance,
    atom_bound,
    tuple(builder.xor_operations),
    tuple(builder.mul2_operations),
    inv_operation,
    tuple(builder.output_operations),
  )
  if result.auxiliary_count != 63:
    raise AssertionError(
      f"expected 63 auxiliaries, constructed {result.auxiliary_count}"
    )
  return result


def aes_sbox_permutation() -> tuple[int, ...]:
  """Return the byte-for-byte standard 256-entry AES S-box."""

  tower_inverse = modinv_gf2_8_permutation()
  values = []
  for value in range(256):
    tower_input = _linear_basis_value(
      value, _AES_TOWER_INPUT_FROBENIUS_2
    )
    # ``modinv_gf2_8_permutation`` packs the tower coordinate sequence
    # most-significant first; the AES basis tables pack it little-endian.
    tower_output = _reverse_byte(
      tower_inverse[_reverse_byte(tower_input)]
    )
    values.append(
      _linear_basis_value(
        tower_output, _AES_TOWER_OUTPUT_FROBENIUS_2
      ) ^ _AES_AFFINE_CONSTANT
    )
  result = tuple(values)
  if len(set(result)) != 256:
    raise AssertionError("the AES S-box is not a permutation")
  if result[0x00] != 0x63 or result[0x53] != 0xED:
    raise AssertionError("the AES S-box basis convention changed")
  return result


def aes_sbox_eliminated_xor_qubo() -> GF2CircuitQubo:
  """Return an exact solver-free 85-auxiliary standard AES S-box QUBO.

  The construction uses the best of all eight Frobenius-twisted
  isomorphisms into the fixed recursive tower, then imposes an invertible
  basis of eight affine output equations.  Gurobi was used only offline to
  choose the basis; coefficient generation is direct integer arithmetic.
  """

  builder = _Builder()
  input_names = tuple(f"x{index}" for index in range(8))
  output_names = tuple(f"s{index}" for index in range(8))
  semantic = input_names + output_names
  builder.physical_variables.update(semantic)

  # Public semantic bytes are packed most-significant first, whereas the
  # original AES basis matrices consume little-endian coordinate sequences.
  standard_inputs_little = tuple(
    frozenset((name,)) for name in reversed(input_names)
  )
  tower_inputs = _basis_supports(
    standard_inputs_little, _AES_TOWER_INPUT_FROBENIUS_2
  )
  tower_outputs, inv_operation = _build_modinv_gf2_8_tower(
    builder, tower_inputs
  )
  sbox_outputs_little = _basis_supports(
    tower_outputs, _AES_TOWER_OUTPUT_FROBENIUS_2
  )
  source_supports = tuple(
    builder.xor(support, frozenset((output_names[7 - index],)))
    for index, support in enumerate(sbox_outputs_little)
  )
  source_constants = tuple(
    (_AES_AFFINE_CONSTANT >> index) & 1 for index in range(8)
  )

  masks = []
  for mask, expected_constant, pivot in _AES_OUTPUT_BASIS:
    support: set[str] = set()
    constant = 0
    for index, source in enumerate(source_supports):
      if (mask >> index) & 1:
        support.symmetric_difference_update(source)
        constant ^= source_constants[index]
    if constant != expected_constant:
      raise AssertionError("the checked-in AES output constant is wrong")
    builder.constrain_parity_equation(
      frozenset(support),
      source_mask=mask,
      constant=constant,
      pivot=pivot,
      quotient_width=2,
    )
    masks.append(mask)
  # Eight equations are equivalent to the original output system only when
  # their source masks have full GF(2) rank.
  basis: dict[int, int] = {}
  for original in masks:
    value = original
    while value:
      position = value.bit_length() - 1
      if position in basis:
        value ^= basis[position]
      else:
        basis[position] = value
        break
  if len(basis) != 8:
    raise AssertionError("the AES output-equation basis is singular")

  atom_bound = builder.atom.absolute_bound()
  dominance = atom_bound // 2 + 1
  total = builder.atom.copy()
  total.add_polynomial(builder.output)
  total.add_polynomial(builder.range, dominance)
  auxiliary = tuple(sorted(
    builder.physical_variables - set(semantic)
  ))
  result = GF2CircuitQubo(
    total.constant,
    tuple(
      (first, second, coefficient)
      for (first, second), coefficient in sorted(total.terms.items())
    ),
    semantic,
    auxiliary,
    dominance,
    atom_bound,
    tuple(builder.xor_operations),
    tuple(builder.mul2_operations),
    inv_operation,
    tuple(builder.output_operations),
    aes_sbox_permutation(),
    tuple(builder.basis_output_operations),
  )
  if result.auxiliary_count != 85:
    raise AssertionError(
      f"expected 85 AES S-box auxiliaries, got {result.auxiliary_count}"
    )
  return result


def verify_modinv_gf2_8_eliminated_xor_qubo(
    encoding: GF2CircuitQubo | None = None,
) -> tuple[bool, str]:
  """Verify all 256 satisfying tower traces and the dominance certificate."""

  if encoding is None:
    encoding = modinv_gf2_8_eliminated_xor_qubo()
  if encoding.auxiliary_count != 63:
    return False, "the construction does not have 63 auxiliaries"
  if 2 * encoding.range_penalty_weight <= encoding.atom_absolute_bound:
    return False, "the range penalty does not dominate the atom lower bound"
  atom_builder = _Builder()
  atom_variables = tuple(f"v{index}" for index in range(8))
  atom_builder._add_mul2_atom(
    tuple(_Affine.variable(name) for name in atom_variables[:6]),
    tuple(_Affine.variable(name) for name in atom_variables[6:]),
  )
  for semantic in product((0, 1), repeat=6):
    energies = []
    for auxiliary in product((0, 1), repeat=2):
      values = dict(zip(atom_variables, semantic + auxiliary))
      energies.append(atom_builder.atom.evaluate(values))
    if min(energies) < 0:
      return False, "the GF(2^2) multiplication atom is negative"
    expected = tuple(semantic[4:]) == tuple(
      _mul_gf2_2(semantic[:2], semantic[2:4])
    )
    if (min(energies) == 0) != expected:
      return False, "the GF(2^2) multiplication atom zero set is wrong"
  inverse_verified, inverse_message = verify_gf2_inversion_qubo(
    modinv_gf2_4_qubo()
  )
  if not inverse_verified:
    return False, f"the GF(2^4) inverse atom failed: {inverse_message}"
  for integer in range(256):
    bits = tuple(
      (integer >> shift) & 1 for shift in reversed(range(8))
    )
    values = encoding.satisfying_assignment(bits)
    if encoding.energy(values) != 0:
      return False, f"the satisfying trace for input {integer} is not zero"
  return (
    True,
    "verified 256 satisfying traces; local atom exactness and the integer "
    "range/dominance lemma prove the projected zero set globally",
  )


def verify_aes_sbox_eliminated_xor_qubo(
    encoding: GF2CircuitQubo | None = None,
) -> tuple[bool, str]:
  """Exhaustively verify the 85-auxiliary standard AES S-box construction."""

  if encoding is None:
    encoding = aes_sbox_eliminated_xor_qubo()
  if encoding.auxiliary_count != 85:
    return False, "the AES S-box construction does not have 85 auxiliaries"
  if len(encoding.basis_output_operations) != 8:
    return False, "the AES S-box does not have eight output-basis equations"
  if sum(
      len(operation.quotient_variables)
      for operation in encoding.basis_output_operations
  ) != 16:
    return False, "the AES output basis does not have 16 quotient bits"
  if 2 * encoding.range_penalty_weight <= encoding.atom_absolute_bound:
    return False, "the range penalty does not dominate the atom lower bound"

  inverse_verified, inverse_message = (
    verify_modinv_gf2_8_eliminated_xor_qubo()
  )
  if not inverse_verified:
    return False, f"the shared tower atoms failed: {inverse_message}"

  def multiply(first: int, second: int) -> int:
    result = 0
    for _ in range(8):
      if second & 1:
        result ^= first
      high = first & 0x80
      first = (first << 1) & 0xFF
      if high:
        first ^= 0x1B
      second >>= 1
    return result

  def power(value: int, exponent: int) -> int:
    result = 1
    while exponent:
      if exponent & 1:
        result = multiply(result, value)
      value = multiply(value, value)
      exponent >>= 1
    return result

  def rotate(value: int, count: int) -> int:
    return ((value << count) | (value >> (8 - count))) & 0xFF

  independent = tuple(
    (
      (0 if value == 0 else power(value, 254))
      ^ rotate(0 if value == 0 else power(value, 254), 1)
      ^ rotate(0 if value == 0 else power(value, 254), 2)
      ^ rotate(0 if value == 0 else power(value, 254), 3)
      ^ rotate(0 if value == 0 else power(value, 254), 4)
      ^ _AES_AFFINE_CONSTANT
    )
    for value in range(256)
  )
  if tuple(encoding.semantic_permutation) != independent:
    return False, "the generated permutation is not the standard AES S-box"

  output_names = encoding.semantic_variables[8:]
  for integer in range(256):
    bits = tuple(
      (integer >> shift) & 1 for shift in reversed(range(8))
    )
    values = encoding.satisfying_assignment(bits)
    if encoding.energy(values) != 0:
      return False, f"the satisfying trace for input {integer} is not zero"
    expected = encoding.semantic_permutation[integer]
    for candidate in range(256):
      candidate_values = dict(values)
      candidate_values.update(zip(
        output_names,
        (
          (candidate >> shift) & 1
          for shift in reversed(range(8))
        ),
      ))
      equations_zero = True
      for operation in encoding.basis_output_operations:
        if operation.constant:
          difference = (
            sum(candidate_values[name] for name in operation.support) - 1
          )
        else:
          if operation.pivot is None:
            return False, "an even output equation has no pivot"
          difference = (
            sum(
              candidate_values[name]
              for name in operation.support
              if name != operation.pivot
            )
            - candidate_values[operation.pivot]
          )
        maximum = (1 << len(operation.quotient_variables)) - 1
        if difference < 0 or difference & 1 or difference // 2 > maximum:
          equations_zero = False
          break
      if equations_zero != (candidate == expected):
        return (
          False,
          f"the output basis accepts byte {candidate} for input {integer}",
        )
  return (
    True,
    "verified the independent standard AES table, all 256 zero-energy "
    "traces, all 65,536 input/output pairs, local atoms, and dominance",
  )

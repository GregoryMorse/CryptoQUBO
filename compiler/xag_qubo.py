"""Compile XOR--AND graphs to ideal QUBOs without LP or ILP.

An XAG register is either a primary input or the AND of two affine XORs of
earlier registers.  Outputs are affine XORs of the registers.  The compiler
eliminates every affine-value wire:

``u = XOR(S)`` becomes ``u = sum(S) - 2*q``.

The quotient needs ``bit_length(floor(len(S)/2))`` Boolean bits.  The integer
range polynomial ``u*(u-1)`` forces the affine expression to be Boolean.
Substitution into the standard AND penalty remains quadratic.  A global
dominance weight makes the construction nonnegative away from the Boolean
affine slice, giving a solver-free ideal QUBO for any supplied XAG.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping, Sequence

from .gf2_circuit_qubo import _Affine, _Polynomial


__all__ = [
  "XAGQubo",
  "compile_xag_qubo",
  "evaluate_xag",
]


@dataclass(frozen=True)
class _XorRange:
  support: tuple[str, ...]
  constant: int
  quotient_variables: tuple[str, ...]
  value: _Affine


@dataclass(frozen=True)
class _AndGate:
  left: _Affine
  right: _Affine
  output: str


@dataclass(frozen=True)
class _XorOutput:
  support: tuple[str, ...]
  constant: int
  pivot: str | None
  quotient_variables: tuple[str, ...]


@dataclass(frozen=True)
class XAGQubo:
  """Sparse solver-free QUBO for one multi-output XAG."""

  input_count: int
  output_count: int
  gate_supports: tuple[tuple[tuple[int, ...], tuple[int, ...]], ...]
  output_supports: tuple[tuple[int, ...], ...]
  gate_constants: tuple[tuple[int, int], ...]
  output_constants: tuple[int, ...]
  output_basis_masks: tuple[int, ...]
  constant: int
  terms: tuple[tuple[str, str, int], ...]
  semantic_variables: tuple[str, ...]
  auxiliary_variables: tuple[str, ...]
  range_penalty_weight: int
  atom_absolute_bound: int
  xor_ranges: tuple[_XorRange, ...]
  and_gates: tuple[_AndGate, ...]
  xor_outputs: tuple[_XorOutput, ...]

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
      inputs: Sequence[int | bool],
  ) -> dict[str, int]:
    if len(inputs) != self.input_count:
      raise ValueError(f"expected {self.input_count} input bits")
    expected, registers = evaluate_xag(
      inputs,
      self.gate_supports,
      self.output_supports,
      gate_constants=self.gate_constants,
      output_constants=self.output_constants,
      return_registers=True,
    )
    input_names = self.semantic_variables[:self.input_count]
    output_names = self.semantic_variables[self.input_count:]
    values = dict(zip(input_names, map(int, inputs)))
    values.update(zip(output_names, map(int, expected)))

    pending_ranges = list(self.xor_ranges)
    pending_gates = list(self.and_gates)
    while pending_ranges or pending_gates:
      progressed = False
      for operation in tuple(pending_ranges):
        if not set(operation.support).issubset(values):
          continue
        total = sum(values[name] for name in operation.support)
        quotient = total // 2
        for position, name in enumerate(operation.quotient_variables):
          values[name] = (quotient >> position) & 1
        if operation.value.evaluate(values) != (
            (total & 1) ^ operation.constant
        ):
          raise AssertionError("an eliminated affine register is incorrect")
        pending_ranges.remove(operation)
        progressed = True
      for operation in tuple(pending_gates):
        dependencies = {
          name for form in (operation.left, operation.right)
          for name, _ in form.terms
        }
        if not dependencies.issubset(values):
          continue
        values[operation.output] = (
          operation.left.evaluate(values)
          & operation.right.evaluate(values)
        )
        pending_gates.remove(operation)
        progressed = True
      if not progressed:
        raise AssertionError("the XAG operation graph is cyclic")

    for operation in self.xor_outputs:
      total = sum(values[name] for name in operation.support)
      if (total & 1) != operation.constant:
        raise AssertionError("the XAG output parity is incorrect")
      if operation.constant:
        quotient = (total - 1) // 2
      else:
        if operation.pivot is None:
          raise AssertionError("an even output equation has no pivot")
        quotient = (
          total - 2 * values[operation.pivot]
        ) // 2
      for position, name in enumerate(operation.quotient_variables):
        values[name] = (quotient >> position) & 1
    missing = (
      set(self.semantic_variables + self.auxiliary_variables) - values.keys()
    )
    if missing:
      raise AssertionError(f"missing XAG witness values: {sorted(missing)}")
    # The independent Boolean evaluator guards against an IR/compiler mismatch.
    for gate, expected_value in zip(
        self.and_gates,
        registers[self.input_count:],
    ):
      if values[gate.output] != expected_value:
        raise AssertionError("the compiled AND trace differs from the XAG")
    return values


def _xor_value(
    registers: Sequence[int | bool],
    support: Sequence[int],
    constant: int = 0,
) -> int:
  value = constant
  for index in support:
    value ^= int(registers[index])
  return value


def evaluate_xag(
    inputs: Sequence[int | bool],
    gate_supports: Sequence[tuple[Sequence[int], Sequence[int]]],
    output_supports: Sequence[Sequence[int]],
    *,
    gate_constants: Sequence[tuple[int, int]] | None = None,
    output_constants: Sequence[int] | None = None,
    return_registers: bool = False,
):
  """Evaluate the canonical support representation of an XAG."""

  gates = tuple(gate_supports)
  outputs = tuple(output_supports)
  gate_constants = (
    ((0, 0),) * len(gates)
    if gate_constants is None else tuple(gate_constants)
  )
  output_constants = (
    (0,) * len(outputs)
    if output_constants is None else tuple(output_constants)
  )
  if len(gate_constants) != len(gates):
    raise ValueError("gate_constants must match the number of XAG gates")
  if len(output_constants) != len(outputs):
    raise ValueError("output_constants must match the number of XAG outputs")
  if any(bit not in (0, 1) for pair in gate_constants for bit in pair):
    raise ValueError("XAG affine constants must be bits")
  if any(bit not in (0, 1) for bit in output_constants):
    raise ValueError("XAG affine constants must be bits")

  registers = list(map(int, inputs))
  for (left, right), (left_constant, right_constant) in zip(
      gates, gate_constants
  ):
    if any(not 0 <= index < len(registers) for index in (*left, *right)):
      raise ValueError("an XAG gate refers to a non-earlier register")
    registers.append(
      _xor_value(registers, left, left_constant)
      & _xor_value(registers, right, right_constant)
    )
  if any(
      not 0 <= index < len(registers)
      for support in outputs for index in support
  ):
    raise ValueError("an XAG output refers to an unknown register")
  outputs = tuple(
    _xor_value(registers, support, constant)
    for support, constant in zip(outputs, output_constants)
  )
  return (outputs, tuple(registers)) if return_registers else outputs


def compile_xag_qubo(
    input_count: int,
    gate_supports: Sequence[tuple[Sequence[int], Sequence[int]]],
    output_supports: Sequence[Sequence[int]],
    *,
    gate_constants: Sequence[tuple[int, int]] | None = None,
    output_constants: Sequence[int] | None = None,
    optimize_output_basis: bool = False,
) -> XAGQubo:
  """Return a solver-free ideal QUBO for a canonical multi-output XAG."""

  if input_count < 0 or not output_supports:
    raise ValueError("an XAG needs nonnegative inputs and at least one output")
  gates = tuple(
    (tuple(map(int, left)), tuple(map(int, right)))
    for left, right in gate_supports
  )
  outputs = tuple(tuple(map(int, support)) for support in output_supports)
  gate_affine_constants = (
    ((0, 0),) * len(gates)
    if gate_constants is None
    else tuple(tuple(map(int, pair)) for pair in gate_constants)
  )
  output_affine_constants = (
    (0,) * len(outputs)
    if output_constants is None
    else tuple(map(int, output_constants))
  )
  # Validate all register references before constructing the polynomial.
  evaluate_xag(
    (0,) * input_count,
    gates,
    outputs,
    gate_constants=gate_affine_constants,
    output_constants=output_affine_constants,
  )

  input_names = tuple(f"x{index}" for index in range(input_count))
  output_names = tuple(f"y{index}" for index in range(len(outputs)))
  semantic = input_names + output_names

  # Alias a terminal AND register directly to one semantic output whenever it
  # has no later consumers.  This recovers the zero-auxiliary AND relation.
  register_consumers = {index: 0 for index in range(input_count + len(gates))}
  for left, right in gates:
    for index in set(left) | set(right):
      register_consumers[index] += 1
  for support in outputs:
    for index in set(support):
      register_consumers[index] += 1
  aliases: dict[int, str] = {}
  for output_index, support in enumerate(outputs):
    if len(support) != 1:
      continue
    register = support[0]
    if (
        register >= input_count
        and register_consumers[register] == 1
        and register not in aliases
    ):
      aliases[register] = output_names[output_index]

  physical: set[str] = set(semantic)
  register_names = list(input_names)
  for gate_index in range(len(gates)):
    register = input_count + gate_index
    name = aliases.get(register, f"and_{gate_index}")
    register_names.append(name)
    physical.add(name)

  atom = _Polynomial()
  ranges = _Polynomial()
  output_penalties = _Polynomial()
  xor_cache: dict[tuple[int, frozenset[str]], _Affine] = {}
  xor_operations: list[_XorRange] = []
  and_operations: list[_AndGate] = []
  output_operations: list[_XorOutput] = []
  next_quotient = 0

  def new_quotients(prefix: str, width: int) -> tuple[str, ...]:
    nonlocal next_quotient
    result = tuple(
      f"{prefix}_{next_quotient + index}" for index in range(width)
    )
    next_quotient += width
    physical.update(result)
    return result

  def materialize(indices: Sequence[int], constant: int = 0) -> _Affine:
    support: set[str] = set()
    for index in indices:
      name = register_names[index]
      if name in support:
        support.remove(name)
      else:
        support.add(name)
    frozen = frozenset(support)
    key = (constant, frozen)
    if not frozen:
      return _Affine(constant, ())
    if len(frozen) == 1 and not constant:
      return _Affine.variable(next(iter(frozen)))
    if key in xor_cache:
      return xor_cache[key]
    if len(frozen) == 1:
      value = _Affine.from_terms(
        {next(iter(frozen)): -1}, constant=1
      )
      xor_cache[key] = value
      return value
    quotient = new_quotients(
      "xor_q", (len(frozen) // 2).bit_length()
    )
    sign = -1 if constant else 1
    terms = {name: sign for name in frozen}
    for position, name in enumerate(quotient):
      terms[name] = -2 * sign * (1 << position)
    value = _Affine.from_terms(terms, constant=constant)
    ranges.add_square(value)
    ranges.add_affine(value, -1)
    xor_operations.append(_XorRange(
      tuple(sorted(frozen)), constant, quotient, value
    ))
    xor_cache[key] = value
    return value

  for gate_index, ((left_support, right_support), constants) in enumerate(
      zip(gates, gate_affine_constants)
  ):
    left = materialize(left_support, constants[0])
    right = materialize(right_support, constants[1])
    output = register_names[input_count + gate_index]
    output_form = _Affine.variable(output)
    # xy - 2xz - 2yz + 3z is the exact nonnegative AND penalty.
    atom.add_product(left, right)
    atom.add_product(left, output_form, -2)
    atom.add_product(right, output_form, -2)
    atom.add_affine(output_form, 3)
    and_operations.append(_AndGate(left, right, output))

  source_output_rows = []
  for output_index, (support_indices, constant) in enumerate(
      zip(outputs, output_affine_constants)
  ):
    output = output_names[output_index]
    support: set[str] = set()
    for index in support_indices:
      name = register_names[index]
      if name in support:
        support.remove(name)
      else:
        support.add(name)
    if output in support:
      support.remove(output)
    else:
      support.add(output)
    source_output_rows.append((frozenset(support), constant))

  def combined_output_row(mask: int):
    support: set[str] = set()
    constant = 0
    for index, (row_support, row_constant) in enumerate(source_output_rows):
      if mask & (1 << index):
        support.symmetric_difference_update(row_support)
        constant ^= row_constant
    return frozenset(support), constant

  if optimize_output_basis:
    candidates = []
    for mask in range(1, 1 << len(outputs)):
      support, _ = combined_output_row(mask)
      quotient_width = ((max(0, len(support) - 1)) // 2).bit_length()
      candidates.append((quotient_width, len(support), mask))
    basis_pivots: dict[int, int] = {}
    selected_masks = []
    for _, _, mask in sorted(candidates):
      reduced = mask
      while reduced:
        pivot = reduced.bit_length() - 1
        if pivot in basis_pivots:
          reduced ^= basis_pivots[pivot]
        else:
          basis_pivots[pivot] = reduced
          selected_masks.append(mask)
          break
      if len(selected_masks) == len(outputs):
        break
    if len(selected_masks) != len(outputs):
      raise AssertionError("failed to select a full-rank output basis")
    output_basis_masks = tuple(selected_masks)
  else:
    output_basis_masks = tuple(1 << index for index in range(len(outputs)))

  for mask in output_basis_masks:
    support, constant = combined_output_row(mask)
    if not support and not constant:
      continue
    quotient = new_quotients(
      "output_q", ((max(0, len(support) - 1)) // 2).bit_length()
    )
    pivot = None if constant else min(support)
    if constant:
      terms = {name: -1 for name in support}
    else:
      terms = {
        name: (-1 if name == pivot else 1) for name in support
      }
    for position, name in enumerate(quotient):
      terms[name] = (
        2 if constant else -2
      ) * (1 << position)
    output_penalties.add_square(
      _Affine.from_terms(terms, constant=constant)
    )
    output_operations.append(_XorOutput(
      tuple(sorted(support)), constant, pivot, quotient
    ))

  atom_bound = atom.absolute_bound()
  dominance = atom_bound // 2 + 1 if xor_operations else 0
  total = atom.copy()
  total.add_polynomial(output_penalties)
  if xor_operations:
    total.add_polynomial(ranges, dominance)
  auxiliary = tuple(sorted(physical - set(semantic)))
  return XAGQubo(
    input_count,
    len(outputs),
    gates,
    outputs,
    gate_affine_constants,
    output_affine_constants,
    output_basis_masks,
    total.constant,
    tuple(
      (first, second, coefficient)
      for (first, second), coefficient in sorted(total.terms.items())
    ),
    semantic,
    auxiliary,
    dominance,
    atom_bound,
    tuple(xor_operations),
    tuple(and_operations),
    tuple(output_operations),
  )

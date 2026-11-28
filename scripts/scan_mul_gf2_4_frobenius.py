#!/usr/bin/env python3
"""Scan Frobenius-equivalent three-atom ``GF(2^4)`` multipliers."""

from __future__ import annotations

from compiler.gf2_circuit_qubo import _Builder
from compiler.gf2_inversion_qubo import (
  _mul_gf2_2,
  _mul_gf2_2_gadget_witnesses,
  mul_gf2_4_bits,
)
from compiler.xor_basis_qubo import optimize_xor_equation_basis


def _bits(value: int, width: int = 4) -> tuple[int, ...]:
  return tuple((value >> shift) & 1 for shift in reversed(range(width)))


def _integer(bits: tuple[int, ...]) -> int:
  result = 0
  for bit in bits:
    result = (result << 1) | bit
  return result


def _square(value: int) -> int:
  bits = _bits(value)
  return _integer(mul_gf2_4_bits(bits, bits))


def _frobenius(value: int, power: int) -> int:
  for _ in range(power % 4):
    value = _square(value)
  return value


def _supports(
    names: tuple[str, ...],
    power: int,
) -> tuple[frozenset[str], ...]:
  outputs: list[set[str]] = [set() for _ in range(4)]
  for input_index, name in enumerate(names):
    column = _frobenius(1 << (3 - input_index), power)
    for output_index in range(4):
      if (column >> (3 - output_index)) & 1:
        outputs[output_index].add(name)
  return tuple(frozenset(output) for output in outputs)


def _evaluate(builder: _Builder, initial: dict[str, int]) -> dict[str, int]:
  values = dict(initial)
  pending_xors = list(builder.xor_operations)
  pending_muls = list(builder.mul2_operations)
  while pending_xors or pending_muls:
    progressed = False
    for operation in tuple(pending_xors):
      if not all(name in values for name in operation.support):
        continue
      total = sum(values[name] for name in operation.support)
      quotient = total // 2
      for position, name in enumerate(operation.quotient_variables):
        values[name] = (quotient >> position) & 1
      pending_xors.remove(operation)
      progressed = True
    for operation in tuple(pending_muls):
      names = {
        name for form in operation.inputs for name, _ in form.terms
      }
      if not names.issubset(values):
        continue
      left = tuple(form.evaluate(values) for form in operation.inputs[:2])
      right = tuple(form.evaluate(values) for form in operation.inputs[2:])
      output = _mul_gf2_2(left, right)
      values.update(zip(operation.outputs, output))
      values.update(zip(
        operation.witnesses,
        _mul_gf2_2_gadget_witnesses(left, right, output),
      ))
      pending_muls.remove(operation)
      progressed = True
    if not progressed:
      raise AssertionError("the multiplication graph is cyclic")
  return values


def main() -> None:
  for power in range(4):
    builder = _Builder()
    left_names = tuple(f"x{index}" for index in range(4))
    right_names = tuple(f"y{index}" for index in range(4))
    output_names = tuple(f"z{index}" for index in range(4))
    semantic = left_names + right_names + output_names
    builder.physical_variables.update(semantic)
    left = _supports(left_names, power)
    right = _supports(right_names, power)
    product = builder.mul4(left, right)
    expected = _supports(output_names, power)
    equations = tuple(
      builder.xor(product[index], expected[index])
      for index in range(4)
    )
    assignments = []
    for first in range(16):
      for second in range(16):
        result = _integer(mul_gf2_4_bits(_bits(first), _bits(second)))
        initial = dict(zip(
          semantic,
          _bits(first) + _bits(second) + _bits(result),
        ))
        assignments.append(_evaluate(builder, initial))
    reusable = [
      tuple(assignment[name] for assignment in assignments)
      for name in builder.physical_variables
      if name not in semantic
    ]
    optimized = optimize_xor_equation_basis(
      equations,
      assignments,
      reusable_truth_columns=reusable,
    )
    internal = len(builder.physical_variables - set(semantic))
    print({
      "frobenius": power,
      "internal_auxiliaries": internal,
      "output_auxiliaries": optimized.new_auxiliary_count,
      "total_auxiliaries": internal + optimized.new_auxiliary_count,
      "output_masks": tuple(
        equation.source_mask for equation in optimized.equations
      ),
      "output_supports": tuple(
        equation.support for equation in optimized.equations
      ),
    })


if __name__ == "__main__":
  main()

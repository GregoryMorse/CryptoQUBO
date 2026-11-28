#!/usr/bin/env python3
"""Optimize the affine output equations of the tower-based AES S-box.

This is an offline discovery script.  It builds the exact recursive
``GF(2^8)`` inverse over the repository's tower basis, applies the real AES
``A2X`` and ``X2S`` basis maps, enumerates every nonzero row combination and
valid integer-parity orientation of the eight output equations, and asks a
small binary model for a minimum-width independent basis.

The generated QUBO itself is solver-free; this script only discovers the
best equivalent system of output parity equations.
"""

from __future__ import annotations

import argparse
import sys
from dataclasses import dataclass
from pathlib import Path

try:
  import gurobipy as gp
except ModuleNotFoundError:
  gp = None

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from compiler.gf2_circuit_qubo import _Builder
from compiler.gf2_inversion_qubo import (
  _modinv_gf2_4_bits,
  _mul_gf2_2,
  _mul_gf2_2_gadget_witnesses,
  modinv_gf2_4_auxiliary_bit,
)


A2X = (0x98, 0xF3, 0xF2, 0x48, 0x09, 0x81, 0xA9, 0xFF)
X2S = (0x58, 0x2D, 0x9E, 0x0B, 0xDC, 0x04, 0x03, 0x24)
X2A = (0x64, 0x78, 0x6E, 0x8C, 0x68, 0x29, 0xDE, 0x60)
AES_AFFINE_CONSTANT = 0x63


@dataclass(frozen=True)
class _Variant:
  mask: int
  constant: int
  support: frozenset[str]
  pivot: str | None
  width: int
  columns: tuple[tuple[int, ...], ...]


def _canonical_column(column: tuple[int, ...]) -> tuple[int, ...]:
  complement = tuple(1 - value for value in column)
  return min(column, complement)


def _matrix_supports(
    inputs: tuple[frozenset[str], ...],
    columns: tuple[int, ...],
) -> tuple[frozenset[str], ...]:
  """Apply ``newbasis_gf2_8`` to little-endian coordinate sequences."""

  outputs: list[set[str]] = [set() for _ in range(8)]
  for index, support in enumerate(inputs):
    column = columns[7 - index]
    for output in range(8):
      if (column >> output) & 1:
        outputs[output].symmetric_difference_update(support)
  return tuple(frozenset(output) for output in outputs)


def _linear_apply(value: int, columns: tuple[int, ...]) -> int:
  result = 0
  for index in range(8):
    if (value >> index) & 1:
      result ^= columns[7 - index]
  return result


def _aes_multiply(first: int, second: int) -> int:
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


def _frobenius(value: int, power: int) -> int:
  for _ in range(power % 8):
    value = _aes_multiply(value, value)
  return value


def _isomorphism_columns(power: int) -> tuple[int, ...]:
  """Map standard AES coordinates to a Frobenius-twisted tower basis."""

  return tuple(
    _linear_apply(_frobenius(1 << (7 - index), power), A2X)
    for index in range(8)
  )


def _output_columns(power: int) -> tuple[int, ...]:
  """Map the twisted tower inverse to standard AES affine output bits."""

  return tuple(
    _linear_apply(
      _linear_apply(
        _frobenius(
          _linear_apply(1 << (7 - index), X2A),
          -power,
        ),
        A2X,
      ),
      X2S,
    )
    for index in range(8)
  )


def _build_tower(
    builder: _Builder,
    inputs: tuple[frozenset[str], ...],
):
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


def _evaluate_internal(
    builder: _Builder,
    inv_operation,
    inputs: tuple[int, ...],
) -> dict[str, int]:
  values = {f"x{index}": value for index, value in enumerate(inputs)}
  pending_xors = list(builder.xor_operations)
  pending_muls = list(builder.mul2_operations)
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
    if not inv_done:
      names = {
        name for form in inv_operation.inputs for name, _ in form.terms
      }
      if names.issubset(values):
        inv_input = tuple(
          form.evaluate(values) for form in inv_operation.inputs
        )
        inv_output = tuple(_modinv_gf2_4_bits(inv_input))
        values.update(zip(inv_operation.outputs, inv_output))
        values[inv_operation.witness] = modinv_gf2_4_auxiliary_bit(
          inv_input + inv_output
        )
        inv_done = True
        progressed = True
    if not progressed:
      raise AssertionError("the tower operation graph is cyclic")
  return values


def _gf2_rank(values: list[int]) -> int:
  basis: dict[int, int] = {}
  for original in values:
    value = original
    while value:
      pivot = value.bit_length() - 1
      if pivot in basis:
        value ^= basis[pivot]
      else:
        basis[pivot] = value
        break
  return len(basis)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--frobenius", type=int, choices=range(8), default=0)
  parser.add_argument(
    "--backend",
    choices=("auto", "gurobi", "pulp"),
    default="auto",
  )
  parser.add_argument("--quiet", action="store_true")
  arguments = parser.parse_args()
  frobenius = arguments.frobenius
  builder = _Builder()
  names = tuple(f"x{index}" for index in range(8))
  outputs = tuple(f"s{index}" for index in range(8))
  builder.physical_variables.update(names + outputs)
  # The public QUBO API numbers semantic bits most-significant first; the
  # original AES implementation and its basis matrices are little-endian.
  aes_inputs = tuple(
    frozenset((name,)) for name in reversed(names)
  )
  tower_inputs = _matrix_supports(
    aes_inputs, _isomorphism_columns(frobenius)
  )
  tower_outputs, inv_operation = _build_tower(builder, tower_inputs)
  sbox_linear_outputs = _matrix_supports(
    tower_outputs, _output_columns(frobenius)
  )
  sources = tuple(
    builder.xor(support, frozenset((outputs[7 - index],)))
    for index, support in enumerate(sbox_linear_outputs)
  )
  constants = tuple(
    (AES_AFFINE_CONSTANT >> index) & 1 for index in range(8)
  )

  traces = []
  for integer in range(256):
    inputs = tuple(
      (integer >> shift) & 1 for shift in reversed(range(8))
    )
    values = _evaluate_internal(builder, inv_operation, inputs)
    for index, support in enumerate(sbox_linear_outputs):
      values[outputs[7 - index]] = (
        sum(values[name] for name in support) & 1
      ) ^ constants[index]
    traces.append(values)

  variants: list[_Variant] = []
  for mask in range(1, 256):
    support: set[str] = set()
    constant = 0
    for index, source in enumerate(sources):
      if (mask >> index) & 1:
        support.symmetric_difference_update(source)
        constant ^= constants[index]
    pivots: tuple[str | None, ...]
    if constant:
      pivots = (None,)
    else:
      pivots = tuple(sorted(support))
    for pivot in pivots:
      quotients = []
      for values in traces:
        if constant:
          difference = sum(values[name] for name in support) - 1
        else:
          assert pivot is not None
          difference = (
            sum(values[name] for name in support if name != pivot)
            - values[pivot]
          )
        if difference < 0 or difference & 1:
          raise AssertionError("invalid parity orientation")
        quotients.append(difference // 2)
      variants.append(_Variant(
        mask,
        constant,
        frozenset(support),
        pivot,
        max(quotients).bit_length(),
        tuple(
          tuple((quotient >> position) & 1 for quotient in quotients)
          for position in range(max(quotients).bit_length())
        ),
      ))

  reusable_columns = {
    _canonical_column(tuple(values.get(name, 0) for values in traces))
    for name in builder.physical_variables
    if name not in outputs
  }
  reusable_columns.add((0,) * len(traces))
  new_columns = sorted({
    _canonical_column(column)
    for variant in variants
    for column in variant.columns
    if _canonical_column(column) not in reusable_columns
  })
  column_index = {
    column: index for index, column in enumerate(new_columns)
  }

  selected = None
  used_column_count = None
  if arguments.backend == "gurobi" and gp is None:
    raise RuntimeError(
      "the Gurobi backend was requested, but gurobipy is not installed"
    )
  if arguments.backend in ("auto", "gurobi") and gp is not None:
    try:
      model = gp.Model("aes-sbox-output-basis")
      model.Params.OutputFlag = 0 if arguments.quiet else 1
      choose = model.addVars(len(variants), vtype=gp.GRB.BINARY, name="v")
      use_column = model.addVars(
        len(new_columns), vtype=gp.GRB.BINARY, name="q"
      )
      model.addConstr(choose.sum() == 8)
      for mask in range(1, 256):
        model.addConstr(
          gp.quicksum(
            choose[index]
            for index, variant in enumerate(variants)
            if variant.mask == mask
          ) <= 1
        )
      for dual in range(1, 256):
        model.addConstr(
          gp.quicksum(
            choose[index]
            for index, variant in enumerate(variants)
            if (variant.mask & dual).bit_count() & 1
          ) >= 1
        )
      for index, variant in enumerate(variants):
        for column in {
            _canonical_column(column) for column in variant.columns
        } - reusable_columns:
          model.addConstr(
            choose[index] <= use_column[column_index[column]]
          )
      model.setObjective(
        use_column.sum() * 1_000_000
        + gp.quicksum(
          choose[index]
          * (variant.width * 1_000 + len(variant.support))
          for index, variant in enumerate(variants)
        ),
        gp.GRB.MINIMIZE,
      )
      model.optimize()
      selected = [
        variant for index, variant in enumerate(variants)
        if choose[index].X > 0.5
      ]
      used_column_count = sum(
        use_column[index].X > 0.5 for index in range(len(new_columns))
      )
    except gp.GurobiError:
      if arguments.backend == "gurobi":
        raise
  if selected is None:
    import pulp

    problem = pulp.LpProblem(
      "aes-sbox-output-basis",
      pulp.LpMinimize,
    )
    choose = [
      pulp.LpVariable(f"v_{index}", cat=pulp.LpBinary)
      for index in range(len(variants))
    ]
    use_column = [
      pulp.LpVariable(f"q_{index}", cat=pulp.LpBinary)
      for index in range(len(new_columns))
    ]
    problem += pulp.lpSum(choose) == 8
    for mask in range(1, 256):
      problem += pulp.lpSum(
        choose[index]
        for index, variant in enumerate(variants)
        if variant.mask == mask
      ) <= 1
    for dual in range(1, 256):
      problem += pulp.lpSum(
        choose[index]
        for index, variant in enumerate(variants)
        if (variant.mask & dual).bit_count() & 1
      ) >= 1
    for index, variant in enumerate(variants):
      for column in {
          _canonical_column(column) for column in variant.columns
      } - reusable_columns:
        problem += (
          choose[index] <= use_column[column_index[column]]
        )
    problem += (
      pulp.lpSum(use_column) * 1_000_000
      + pulp.lpSum(
        choose[index]
        * (variant.width * 1_000 + len(variant.support))
        for index, variant in enumerate(variants)
      )
    )
    status = problem.solve(pulp.PULP_CBC_CMD(msg=not arguments.quiet))
    if status != pulp.LpStatusOptimal:
      raise RuntimeError(
        f"CBC failed to optimize the output basis: {pulp.LpStatus[status]}"
      )
    selected = [
      variant for index, variant in enumerate(variants)
      if pulp.value(choose[index]) > 0.5
    ]
    used_column_count = sum(
      pulp.value(variable) > 0.5 for variable in use_column
    )
  if _gf2_rank([variant.mask for variant in selected]) != 8:
    raise AssertionError("the selected source masks do not have rank eight")
  print(f"frobenius: {frobenius}")
  print(f"internal auxiliary variables: {len(builder.physical_variables) - 16}")
  print(f"variants: {len(variants)}")
  print(f"potential new quotient columns: {len(new_columns)}")
  print(
    "distinct new quotient columns: "
    f"{used_column_count}"
  )
  print(f"quotient width: {sum(variant.width for variant in selected)}")
  print("direct-source widths:")
  for index in range(8):
    direct = min(
      (
        variant.width,
        variant.pivot,
        len(variant.support),
      )
      for variant in variants
      if variant.mask == 1 << index
    )
    print(index, direct)
  for variant in selected:
    print({
      "mask": f"0x{variant.mask:02x}",
      "constant": variant.constant,
      "pivot": variant.pivot,
      "width": variant.width,
      "support": tuple(sorted(variant.support)),
      "new_columns": sum(
        _canonical_column(column) not in reusable_columns
        for column in variant.columns
      ),
    })


if __name__ == "__main__":
  main()

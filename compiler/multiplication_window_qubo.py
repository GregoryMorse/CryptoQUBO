"""Finite carry-aware windows for multiplication technology mapping.

A window is a genuine circuit macro:

``carry_in + weighted selected products = output + 2**width * carry_out``.

It can cover any subset of a partial-product array, not only a complete
rectangular multiplier.  The relation builder and structural signal library
are solver-independent; exact QUBO exposure is intentionally a later,
shortlisted step.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import product
from typing import Callable, Sequence

from .arithmetic_relation_tiles import (
  ArithmeticRelationTile,
  weighted_product_balance_tile,
)
from .generalized_gate_qubo import CompiledGeneralizedGateQubo


__all__ = [
  "MultiplicationWindowRelation",
  "low_three_column_streaming_tile",
  "low_three_column_state_exposing_tile",
  "low_three_column_six_state_tile",
  "low_three_column_multiplication_tile",
  "low_two_column_multiplication_tile",
  "make_multiplication_window_relation",
  "multiplication_window_product_balance_tile",
  "multiplication_window_product_witnesses",
  "multiplication_window_candidate_columns",
]


# Variables:
#   a0, a1, b0, b1, y0, y1, carry2_0, __a0b1
# Coefficient order is constant, linear, then lexicographic pairs.  This exact
# certificate was found by the local-window miner and exhaustively verified
# on all 2**8 lifted rows.
_LOW_TWO_COLUMN_COEFFICIENTS = (
  0,
  0, 0, 0, 0, 3, 3, 8, 4,
  0, 1, 1, -2, 0, 0, -2,
  1, 0, 0, -2, -4, 2,
  0, -2, -2, -3, 2,
  0, 0, 0, -2,
  0, -1, 0,
  6, -4,
  -6,
)

_LOW_THREE_COLUMN_COEFFICIENTS = (
  0,
  0, 0, 0, 0, 0, 0, 22, 12, 19, 86, 256, 24, 33, 53, 33,
  0, 0, 4, 4, 4, -13, 0, 1, -6, 0, -16, -9, 7, 3,
  0, 4, 4, 0, 0, -8, -4, -8, -16, 8, 4, -12, 4, 4,
  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -8, 0, 0, -13, -8, -3,
  -14, -16, 8, 7, 3, -5,
  0, 0, 0, 0, 0, 0, -8, 0, -8, 0, 0, 0, 0, 0, -8, 0, -8,
  0, 0, 0, -13, -18, -40, 0, 9, 13, 9, 24, 48, 96,
  -16, -24, -24, -24, 80, 148,
  -12, -40, -52, -40, 252,
  -24, -80, -104, -80,
  -48, -140, -176,
  -148, 12, 4, 12, 52, 40, 52,
)

# Exact rank-five GF(2) quotient of the six-state low-three-column stream.
# Kernel direction 011101 eliminates carry3.b1 and xors it into three product
# witnesses.  Variable order is a0..a2,b0..b2,y0..y2 followed by the five
# states documented in low_three_column_streaming_tile().
# The final two unit changes add q2*(1-a0), removing the raw certificate's
# only alternate zero label while preserving maximum coefficient 42.
_LOW_THREE_COLUMN_FIVE_STATE_COEFFICIENTS = (
  0,
  0, 0, 0, 0, 0, 0, 18, 11, 6, 23, 36, 27, 32, 23,
  0, 0, 1, 11, 2, -9, 0, 10, 21, -17, -20, -15, -10,
  0, 9, 1, 0, -8, -10, -5, -10, 11, 5, -5, 5,
  1, 0, 0, 0, 0, 2, 4, 0, -2, -2, -6, 0, 0,
  -10, -10, -5, -9, 10, 5, -3, 0,
  0, -6, 0, 10, 20, -29, 0, -21, -10,
  -1, 0, 2, 4, 0, -6, -2, -2,
  8, 1, 1, -2, 0, 7, -1,
  6, 12, -12, -6, 2, -6,
  31, -17, -21, -18, -21,
  -34, -42, -36, -35,
  7, 13, 17,
  27, 23,
  20,
)


def _compiled_atom(
  variables: tuple[str, ...],
  semantic_variables: int,
  coefficients: tuple[int, ...],
) -> CompiledGeneralizedGateQubo:
  expected = 1 + len(variables) * (len(variables) + 1) // 2
  if len(coefficients) != expected:
    raise AssertionError("mined multiplication macro has a bad dimension")
  linear = tuple(coefficients[1:1 + len(variables)])
  position = 1 + len(variables)
  quadratic = []
  for first in range(len(variables)):
    for second in range(first + 1, len(variables)):
      coefficient = coefficients[position]
      position += 1
      if coefficient:
        quadratic.append((first, second, coefficient))
  return CompiledGeneralizedGateQubo(
    variables,
    semantic_variables,
    len(variables) - semantic_variables,
    coefficients[0],
    linear,
    tuple(quadratic),
  )


def low_two_column_multiplication_tile() -> ArithmeticRelationTile:
  """Return the exact one-auxiliary low-corner multiplication macro.

  It consumes the three partial products in columns zero and one:

  ``a0*b0 + 2*(a0*b1 + a1*b0) = y0 + 2*y1 + 4*carry2``.

  An ordinary product-balance construction witnesses two of those products;
  this mined macro needs only ``a0*b1`` and has maximum coefficient eight.
  """

  inputs = ("a0", "a1", "b0", "b1")
  outputs = ("y0", "y1", "carry2_0")
  variables = inputs + outputs + ("__a0b1",)

  def predicate(values):
    return (
      values["a0"] * values["b0"]
      + 2 * (
        values["a0"] * values["b1"]
        + values["a1"] * values["b0"]
      )
      == values["y0"] + 2 * values["y1"] + 4 * values["carry2_0"]
    )

  return ArithmeticRelationTile(
    "low-two-column-multiplication",
    inputs,
    outputs,
    (
      "a0*b0 + 2*(a0*b1 + a1*b0) "
      "= y0 + 2*y1 + 4*carry2",
    ),
    _compiled_atom(
      variables,
      len(inputs) + len(outputs),
      _LOW_TWO_COLUMN_COEFFICIENTS,
    ),
    predicate,
    (
      "exact mined low-corner macro; one product witness instead of two; "
      "maximum coefficient=8"
    ),
  )


def low_three_column_multiplication_tile() -> ArithmeticRelationTile:
  """Return the mined four-auxiliary low three-column 3-row macro."""

  inputs = ("a0", "a1", "a2", "b0", "b1", "b2")
  outputs = ("y0", "y1", "y2", "carry3_0", "carry3_1")
  auxiliaries = ("__a0b1", "__a0b2", "__a1b1", "__a2b0")
  variables = inputs + outputs + auxiliaries

  def predicate(values):
    products = (
      values["a0"] * values["b0"]
      + 2 * (
        values["a0"] * values["b1"]
        + values["a1"] * values["b0"]
      )
      + 4 * (
        values["a0"] * values["b2"]
        + values["a1"] * values["b1"]
        + values["a2"] * values["b0"]
      )
    )
    return products == (
      values["y0"]
      + 2 * values["y1"]
      + 4 * values["y2"]
      + 8 * values["carry3_0"]
      + 16 * values["carry3_1"]
    )

  return ArithmeticRelationTile(
    "low-three-column-multiplication",
    inputs,
    outputs,
    (
      "a0*b0 + 2*(a0*b1+a1*b0) "
      "+ 4*(a0*b2+a1*b1+a2*b0) "
      "= y0 + 2*y1 + 4*y2 + 8*carry3",
    ),
    _compiled_atom(
      variables,
      len(inputs) + len(outputs),
      _LOW_THREE_COLUMN_COEFFICIENTS,
    ),
    predicate,
    (
      "exact mined low-three-column macro; four product witnesses instead "
      "of five; maximum coefficient=256"
    ),
  )


def low_three_column_six_state_tile() -> ArithmeticRelationTile:
  """Return an exact six-state low-three-bit multiplication transducer.

  This is the same mined QUBO as :func:`low_three_column_multiplication_tile`,
  but its two carry outputs are hidden together with the four product
  witnesses.  Consequently it exposes

  ``(a * b) mod 8``

  using six state variables.  The carry coordinates are the first two state
  variables and can be shared with a high-column continuation.  No solver is
  needed to construct the transducer.
  """

  inputs = ("a0", "a1", "a2", "b0", "b1", "b2")
  outputs = ("y0", "y1", "y2")
  state = (
    "carry3_0", "carry3_1",
    "__a0b1", "__a0b2", "__a1b1", "__a2b0",
  )
  variables = inputs + outputs + state

  def predicate(values):
    products = (
      values["a0"] * values["b0"]
      + 2 * (
        values["a0"] * values["b1"]
        + values["a1"] * values["b0"]
      )
      + 4 * (
        values["a0"] * values["b2"]
        + values["a1"] * values["b1"]
        + values["a2"] * values["b0"]
      )
    )
    return products == (
      values["y0"]
      + 2 * values["y1"]
      + 4 * values["y2"]
      + 8 * values["carry3_0"]
      + 16 * values["carry3_1"]
    )

  return ArithmeticRelationTile(
    "low-three-bit-multiplication-stream",
    inputs,
    outputs,
    (
      "(a mod 8)*(b mod 8) = y0 + 2*y1 + 4*y2 + 8*carry3 "
      "within the first three product columns",
    ),
    _compiled_atom(variables, len(inputs) + len(outputs),
                   _LOW_THREE_COLUMN_COEFFICIENTS),
    predicate,
    (
      "solver-free exact low-three-bit transducer; two carry states plus "
      "four mined witnesses; maximum coefficient=256"
    ),
  )


def low_three_column_streaming_tile() -> ArithmeticRelationTile:
  """Return the exact five-state low-three-bit multiplication transducer.

  Starting from the two carry bits and four witnesses of the mined window,
  quotient by GF(2) kernel direction ``011101``.  In symbolic terms this
  removes the high carry and replaces three witnesses by their XOR with it:

  ``carry0, a0*b1^h, a0*b2^h, a1*b1, a2*b0^h``, where
  ``h=a0*a1*a2*b0*b1*b2``.  The eliminated high carry is precisely this
  all-ones indicator, so the three XOR coordinates are ordinary products
  punctured only at ``7*7``.

  The resulting coefficient table is checked in, so construction is entirely
  solver-free.  Its maximum coefficient is 42.
  """

  inputs = ("a0", "a1", "a2", "b0", "b1", "b2")
  outputs = ("y0", "y1", "y2")
  state = (
    "carry3_0",
    "__a0b1_xor_carry3_1",
    "__a0b2_xor_carry3_1",
    "__a1b1",
    "__a2b0_xor_carry3_1",
  )
  variables = inputs + outputs + state

  def predicate(values):
    left = sum(values[f"a{bit}"] << bit for bit in range(3))
    right = sum(values[f"b{bit}"] << bit for bit in range(3))
    low = sum(values[f"y{bit}"] << bit for bit in range(3))
    return low == (left * right) & 7

  return ArithmeticRelationTile(
    "low-three-bit-multiplication-stream",
    inputs,
    outputs,
    ("low3 = ((a mod 8)*(b mod 8)) mod 8",),
    _compiled_atom(
      variables,
      len(inputs) + len(outputs),
      _LOW_THREE_COLUMN_FIVE_STATE_COEFFICIENTS,
    ),
    predicate,
    (
      "solver-free exact five-state GF(2) quotient; kernel=011101; "
      "maximum coefficient=42"
    ),
  )


def low_three_column_state_exposing_tile() -> ArithmeticRelationTile:
  """Expose the five quotient coordinates as composable circuit wires.

  The coefficients are identical to :func:`low_three_column_streaming_tile`.
  Only variable ownership changes: the state coordinates become outputs
  instead of local auxiliaries, allowing a high-column continuation to couple
  to them without allocating duplicates.
  """

  inputs = ("a0", "a1", "a2", "b0", "b1", "b2")
  low_outputs = ("y0", "y1", "y2")
  state = (
    "carry3_0",
    "__a0b1_xor_carry3_1",
    "__a0b2_xor_carry3_1",
    "__a1b1",
    "__a2b0_xor_carry3_1",
  )
  outputs = low_outputs + state
  variables = inputs + outputs

  def predicate(values):
    left = sum(values[f"a{bit}"] << bit for bit in range(3))
    right = sum(values[f"b{bit}"] << bit for bit in range(3))
    low = sum(values[f"y{bit}"] << bit for bit in range(3))
    if low != (left * right) & 7:
      return False
    low_total = sum(
      (
        ((left >> first) & 1) & ((right >> second) & 1)
      ) << (first + second)
      for first in range(3)
      for second in range(3)
      if first + second < 3
    )
    carry = low_total >> 3
    high_carry = carry >> 1 & 1
    expected = (
      carry & 1,
      ((left & 1) & (right >> 1 & 1)) ^ high_carry,
      ((left & 1) & (right >> 2 & 1)) ^ high_carry,
      (left >> 1 & 1) & (right >> 1 & 1),
      ((left >> 2 & 1) & (right & 1)) ^ high_carry,
    )
    actual = tuple(values[name] for name in state)
    return actual == expected

  return ArithmeticRelationTile(
    "low-three-bit-multiplication-state-interface",
    inputs,
    outputs,
    ("low3 = ((a mod 8)*(b mod 8)) mod 8 with five quotient states",),
    _compiled_atom(
      variables,
      len(variables),
      _LOW_THREE_COLUMN_FIVE_STATE_COEFFICIENTS,
    ),
    predicate,
    (
      "exact state-exposing form of the five-state kernel-011101 stream; "
      "local auxiliaries=0"
    ),
  )


@dataclass(frozen=True)
class MultiplicationWindowRelation:
  first_bits: int
  second_bits: int
  start: int
  stop: int
  products: tuple[tuple[int, int], ...]
  carry_in_bits: int
  carry_out_bits: int
  variable_names: tuple[str, ...]
  table: tuple[bool, ...]
  row_values: tuple[tuple[int, int, int, int, int], ...]

  @property
  def input_count(self) -> int:
    return len(self.variable_names)

  @property
  def output_bits(self) -> int:
    return self.stop - self.start


def make_multiplication_window_relation(
  first_bits: int,
  second_bits: int,
  start: int,
  stop: int,
  *,
  products: Sequence[tuple[int, int]] | None = None,
  carry_in_bits: int = 0,
  carry_out_bits: int = 0,
) -> MultiplicationWindowRelation:
  """Build an exact local multiplication relation.

  Factor coordinates and all encoded integers are little-endian. Products
  must lie in columns ``[start, stop)``. Carry values outside the reachable
  range are still handled exactly, which makes every returned relation safe
  for unrestricted composition.
  """

  if min(first_bits, second_bits) < 1:
    raise ValueError("factor widths must be positive")
  if not 0 <= start < stop <= first_bits + second_bits:
    raise ValueError("window is outside the product columns")
  if min(carry_in_bits, carry_out_bits) < 0:
    raise ValueError("carry widths must be nonnegative")
  if products is None:
    selected = tuple(
      (first, second)
      for first in range(first_bits)
      for second in range(second_bits)
      if start <= first + second < stop
    )
  else:
    selected = tuple(dict.fromkeys(
      (int(first), int(second)) for first, second in products
    ))
  if not selected:
    raise ValueError("a multiplication window needs at least one product")
  if any(
    not 0 <= first < first_bits
    or not 0 <= second < second_bits
    or not start <= first + second < stop
    for first, second in selected
  ):
    raise ValueError("a selected product lies outside the window")

  output_bits = stop - start
  names = (
    tuple(f"a{bit}" for bit in range(first_bits))
    + tuple(f"b{bit}" for bit in range(second_bits))
    + tuple(f"cin{bit}" for bit in range(carry_in_bits))
    + tuple(f"y{start + bit}" for bit in range(output_bits))
    + tuple(f"cout{bit}" for bit in range(carry_out_bits))
  )
  table = []
  rows = []
  for bits in product((0, 1), repeat=len(names)):
    position = 0
    left = sum(bits[position + bit] << bit for bit in range(first_bits))
    position += first_bits
    right = sum(bits[position + bit] << bit for bit in range(second_bits))
    position += second_bits
    carry_in = sum(
      bits[position + bit] << bit for bit in range(carry_in_bits)
    )
    position += carry_in_bits
    output = sum(
      bits[position + bit] << bit for bit in range(output_bits)
    )
    position += output_bits
    carry_out = sum(
      bits[position + bit] << bit for bit in range(carry_out_bits)
    )
    weighted_products = sum(
      (
        (left >> first & 1)
        & (right >> second & 1)
      ) << (first + second - start)
      for first, second in selected
    )
    valid = (
      carry_in + weighted_products
      == output + (carry_out << output_bits)
    )
    table.append(valid)
    rows.append((left, right, carry_in, output, carry_out))
  return MultiplicationWindowRelation(
    first_bits,
    second_bits,
    start,
    stop,
    selected,
    carry_in_bits,
    carry_out_bits,
    names,
    tuple(table),
    tuple(rows),
  )


def multiplication_window_product_witnesses(
  relation: MultiplicationWindowRelation,
  absorbed_unit_product: int = 0,
) -> tuple[tuple[int, int], ...]:
  """Return the products witnessed by the exact global window balance.

  Every product in the first window column has unit weight after division by
  ``2**start``.  One such product is absorbed directly by the nonnegative
  unit-product balance atom; all other products become ordinary witnesses.
  """

  unit = tuple(
    pair for pair in relation.products if sum(pair) == relation.start
  )
  if not 0 <= absorbed_unit_product < len(unit):
    raise ValueError("absorbed unit product is outside the first column")
  absorbed = unit[absorbed_unit_product]
  return tuple(pair for pair in relation.products if pair != absorbed)


def multiplication_window_product_balance_tile(
  relation: MultiplicationWindowRelation,
  absorbed_unit_product: int = 0,
) -> ArithmeticRelationTile:
  """Compile a whole carry-aware window with ``products-1`` witnesses.

  Unlike a composition of independent column transitions this atom has no
  internal carry wires.  It exposes one weighted balance across all output
  columns, absorbs one first-column product, and witnesses every other
  selected product.  This is an exact solver-free source codebook for
  subsequent nonlinear quotient searches.
  """

  unit = tuple(
    pair for pair in relation.products if sum(pair) == relation.start
  )
  if not 0 <= absorbed_unit_product < len(unit):
    raise ValueError("absorbed unit product is outside the first column")
  absorbed = unit[absorbed_unit_product]
  ordered_pairs = (
    absorbed,
    *(pair for pair in relation.products if pair != absorbed),
  )
  affine = {
    f"cin{bit}": 1 << bit for bit in range(relation.carry_in_bits)
  }
  affine.update({
    f"y{relation.start + bit}": -(1 << bit)
    for bit in range(relation.output_bits)
  })
  affine.update({
    f"cout{bit}": -(1 << (relation.output_bits + bit))
    for bit in range(relation.carry_out_bits)
  })
  products = tuple(
    (f"a{first}", f"b{second}", 1 << (first + second - relation.start))
    for first, second in ordered_pairs
  )
  outputs = (
    tuple(f"y{relation.start + bit}" for bit in range(relation.output_bits))
    + tuple(f"cout{bit}" for bit in range(relation.carry_out_bits))
  )
  tile = weighted_product_balance_tile(
    affine,
    products,
    name=(
      f"multiplication-window-product-balance-"
      f"{relation.start}-{relation.stop}"
    ),
    output_names=outputs,
    auxiliary_prefix="__window_product",
  )
  if tile.local_auxiliaries != len(relation.products) - 1:
    raise AssertionError("the global window balance has a bad witness count")
  return tile


def multiplication_window_candidate_columns(
  relation: MultiplicationWindowRelation,
) -> tuple[tuple[str, tuple[int, ...]], ...]:
  """Enumerate reusable products, carry states, and threshold coordinates."""

  candidates: dict[tuple[int, ...], str] = {}

  def add(name: str, function: Callable[[int, int, int, int, int], int]):
    column = tuple(
      int(bool(function(left, right, carry_in, output, carry_out)))
      for left, right, carry_in, output, carry_out in relation.row_values
    )
    if not any(column) or all(column):
      return
    complement = tuple(1 ^ value for value in column)
    candidates.setdefault(min(column, complement), name)

  for first, second in relation.products:
    add(
      f"a{first}*b{second}",
      lambda left, right, _cin, _output, _cout,
      first=first, second=second: (
        (left >> first & 1) & (right >> second & 1)
      ),
    )
  traces = []
  maximum_carries = [0] * (relation.output_bits + 1)
  for left, right, carry_in, _output, _carry_out in relation.row_values:
    carry = carry_in
    states = [carry]
    for column in range(relation.start, relation.stop):
      carry += sum(
        (left >> first & 1) & (right >> second & 1)
        for first, second in relation.products
        if first + second == column
      )
      carry >>= 1
      states.append(carry)
    traces.append(tuple(states))
    for index, value in enumerate(states):
      maximum_carries[index] = max(maximum_carries[index], value)
  trace_by_row = dict(zip(relation.row_values, traces))
  for boundary, maximum in enumerate(maximum_carries):
    if boundary in (0, relation.output_bits):
      # These states are already the semantic carry-in/carry-out wires.
      continue
    column = relation.start + boundary
    for bit in range(maximum.bit_length()):
      add(
        f"carry[{column}].b{bit}",
        lambda left, right, carry_in, output, carry_out,
        boundary=boundary, bit=bit, trace_by_row=trace_by_row: (
          trace_by_row[
            left, right, carry_in, output, carry_out
          ][boundary] >> bit & 1
        ),
      )
    for threshold in range(1, maximum + 1):
      add(
        f"carry[{column}]>={threshold}",
        lambda left, right, carry_in, output, carry_out,
        boundary=boundary, threshold=threshold,
        trace_by_row=trace_by_row: (
          trace_by_row[
            left, right, carry_in, output, carry_out
          ][boundary] >= threshold
        ),
      )
  return tuple(
    sorted(
      ((name, column) for column, name in candidates.items()),
      key=lambda item: item[0],
    )
  )

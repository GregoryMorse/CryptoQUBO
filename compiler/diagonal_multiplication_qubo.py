"""Diagonal-carry interfaces for subquadratic multiplication QUBOs.

Every multiplication column is a sum of existing quadratic terms ``a_i*b_j``
and a small integer carry.  If the finite transition

``carry_in + sum(a_i*b_i) = output + 2*carry_out``

has an ideal quadratic potential using only binary carry coordinates, then
placing that potential at every column gives an exact rectangular multiplier
with ``O((r+s)*log(min(r,s)))`` internal variables.  This module defines the
finite relation and the carry trace independently of any synthesis method.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

from .arithmetic_relation_tiles import ArithmeticRelationTile
from .generalized_gate_qubo import CompiledGeneralizedGateQubo


__all__ = [
  "DiagonalMultiplicationTransition",
  "diagonal_carry_trace",
  "diagonal_multiplication_transition_tile",
  "diagonal_multiplier_auxiliary_count",
  "diagonal_multiplier_tile",
  "diagonal_multiplier_witness",
  "diagonal_multiplier_carry_bound",
  "verified_diagonal_transition_local_lower_bound",
]


_DIAGONAL_TRANSITION_COEFFICIENTS = {
  1: (0, 0, 0, 3, 1, -2, -2),
  2: (
    0, 0, 0, 0, 0, 3, 1, 10, 4, 0, 1, 0, 0, 0, 0, -2, 0, 1,
    -2, 2, -4, 2, 0, 0, 0, 0, -2, -2, 2, -4, 2, -4, 8, -4, -8, 4,
    -8,
  ),
  3: (
    0, 0, 0, 0, 0, 0, 0, 3, 6, 1, 34, 10, 4, 4, 0, 0, 1, 0, 0,
    -2, 4, 2, -8, -4, 2, 2, 0, 0, 1, 0, 0, 0, 0, 0, 0, -2, 0, 0,
    0, 1, 0, 0, 0, 0, 0, 0, -2, 0, 0, -2, 4, 2, -8, -4, 2, 2, 0,
    0, 0, 0, 0, 0, -2, 0, 0, 0, 0, 0, 0, 0, -2, -8, -4, 16, 8, -4,
    -4, 9, -30, -16, 8, 8, -14, -8, 4, 4, 30, -16, -16, -8, -8, 4,
  ),
  4: (
    0, 0, 0, 0, 0, 0, 0, 0, 0, 3, 6, 1,
    36, 10, 4, 4, 4, 0, 0, 0, 1, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, -2, 0, 0, 0, 1,
    0, 0, 0, 0, 0, 0, 0, -2, 0, 0, 0, 0,
    0, 1, 0, 0, 0, 0, 0, 0, 0, -2, 0, 0,
    0, 0, 1, -2, 4, 2, -8, -4, 2, 2, 2, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, -2, 0, 0,
    0, 0, 0, 0, 0, -2, 0, 0, 0, 0, 0, 0,
    0, 0, 0, -2, 0, -2, 4, 2, -8, -4, 2, 2,
    2, -8, -4, 16, 8, -4, -4, -4, 8, -32, -16, 8,
    8, 8, -16, -8, 4, 4, 4, 32, -16, -16, -16, -8,
    -8, -8, 4, 4, 4,
  ),
}


def _compiled_atom(
  variables: tuple[str, ...],
  semantic_variables: int,
  coefficients: tuple[int, ...],
) -> CompiledGeneralizedGateQubo:
  expected = 1 + len(variables) * (len(variables) + 1) // 2
  if len(coefficients) != expected:
    raise AssertionError("diagonal transition certificate has bad dimension")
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
    tuple(coefficients[1:1 + len(variables)]),
    tuple(quadratic),
  )


def diagonal_multiplier_carry_bound(term_count: int) -> int:
  """Return the number of legal steady-state carry values, ``0..m-1``."""

  if not isinstance(term_count, int) or term_count <= 0:
    raise ValueError("term_count must be a positive integer")
  return term_count


def verified_diagonal_transition_local_lower_bound(term_count: int) -> int:
  """Return a checked product-sum restriction lower bound for ``m=4..6``.

  Fixing ``carry_in=0`` turns the diagonal transition into
  ``sum(a_i*b_i)=z+2*carry_out``, exactly the complete binary product-sum
  graph up to a variable permutation.  Hence every auxiliary lower bound for
  that graph also applies to the transition.
  """

  from .product_sum_qubo import (
    five_product_trade_clique_certificate,
    four_product_trade_clique_certificate,
    six_product_trade_clique_certificate,
    verify_product_sum_trade_clique,
  )

  factories = {
    4: four_product_trade_clique_certificate,
    5: five_product_trade_clique_certificate,
    6: six_product_trade_clique_certificate,
  }
  if term_count not in factories:
    raise ValueError("checked restriction lower bounds currently cover m=4..6")
  certificate = factories[term_count]()
  valid, message = verify_product_sum_trade_clique(term_count, certificate)
  if not valid:
    raise AssertionError(message)
  return certificate.auxiliary_lower_bound


def _bits_integer(bits: Sequence[int | bool]) -> int:
  value = 0
  for bit in bits:
    value = (value << 1) | int(bit)
  return value


@dataclass(frozen=True)
class DiagonalMultiplicationTransition:
  """One padded diagonal multiplication column.

  Variables are ordered as ``a[0:m], b[0:m], output, carry_in, carry_out``.
  The two carry fields are big-endian.  Missing edge products are represented
  by substituting zero for either member of the corresponding pair.
  """

  term_count: int

  def __post_init__(self) -> None:
    diagonal_multiplier_carry_bound(self.term_count)

  @property
  def carry_bits(self) -> int:
    return (self.term_count - 1).bit_length()

  @property
  def n(self) -> int:
    return 2 * self.term_count + 1 + 2 * self.carry_bits

  @property
  def arity(self) -> int:
    return self.n

  def split(
    self, values: Sequence[int | bool]
  ) -> tuple[tuple[int, ...], tuple[int, ...], int, int, int]:
    if len(values) != self.n:
      raise TypeError(f"diagonal transition expects {self.n} bits")
    m = self.term_count
    w = self.carry_bits
    first = tuple(map(int, values[:m]))
    second = tuple(map(int, values[m:2 * m]))
    output = int(values[2 * m])
    carry_in = _bits_integer(values[2 * m + 1:2 * m + 1 + w])
    carry_out = _bits_integer(values[2 * m + 1 + w:])
    return first, second, output, carry_in, carry_out

  def __call__(self, *values: int | bool) -> bool:
    first, second, output, carry_in, carry_out = self.split(values)
    bound = diagonal_multiplier_carry_bound(self.term_count)
    return (
      carry_in < bound
      and carry_out < bound
      and carry_in + sum(a * b for a, b in zip(first, second))
      == output + 2 * carry_out
    )


def diagonal_multiplication_transition_tile(
  term_count: int,
) -> ArithmeticRelationTile:
  """Return the checked local transition for ``term_count <= 4``.

  The width-two certificate uses witness ``a0*b0``.  The width-three
  certificate uses ``a1*b1`` and ``a2*b2``.  Width four uses ``a1*b1``,
  ``a2*b2``, and ``a0*b0``.  These witnesses are local state bits; the
  arithmetic carry is represented separately in binary.
  """

  if term_count not in _DIAGONAL_TRANSITION_COEFFICIENTS:
    raise ValueError("checked diagonal transition tiles currently cover m=1..4")
  relation = DiagonalMultiplicationTransition(term_count)
  carry_in = tuple(f"cin{bit}" for bit in range(relation.carry_bits))
  carry_out = tuple(f"cout{bit}" for bit in range(relation.carry_bits))
  local_count = max(0, term_count - 1)
  auxiliaries = tuple(f"__q{index}" for index in range(local_count))
  semantic = (
    tuple(f"a{index}" for index in range(term_count))
    + tuple(f"b{index}" for index in range(term_count))
    + ("z",)
    + carry_in
    + carry_out
  )
  variables = semantic + auxiliaries

  def predicate(values):
    return relation(*(values[name] for name in semantic))

  return ArithmeticRelationTile(
    f"diagonal-multiplication-transition-{term_count}",
    tuple(f"a{index}" for index in range(term_count))
    + tuple(f"b{index}" for index in range(term_count))
    + carry_in,
    ("z",) + carry_out,
    ("carry_in + sum(a_i*b_i) = z + 2*carry_out",),
    _compiled_atom(
      variables,
      len(semantic),
      _DIAGONAL_TRANSITION_COEFFICIENTS[term_count],
    ),
    predicate,
    (
      "exact exhaustive finite diagonal transition; "
      f"carry bits={relation.carry_bits}; local auxiliaries={local_count}"
    ),
  )


def diagonal_multiplier_auxiliary_count(first_bits: int, second_bits: int) -> int:
  """Return the checked diagonal construction's exact internal width."""

  if first_bits <= 0 or second_bits <= 0:
    raise ValueError("factor widths must be positive")
  m = min(first_bits, second_bits)
  if m > 4:
    raise ValueError("checked diagonal multiplier tiles currently cover m<=4")
  columns = first_bits + second_bits
  carry_bits = DiagonalMultiplicationTransition(m).carry_bits
  local = max(0, m - 1)
  return (columns - 1) * carry_bits + columns * local


def _add_named_certificate(
  compiled: CompiledGeneralizedGateQubo,
  mapping: Sequence[str | None],
  linear: dict[str, int],
  quadratic: dict[tuple[str, str], int],
) -> int:
  """Add one certificate after substituting fixed-zero variables."""

  if len(mapping) != len(compiled.variables):
    raise AssertionError("diagonal tile mapping has bad dimension")
  for name, coefficient in zip(mapping, compiled.linear):
    if name is not None and coefficient:
      linear[name] = linear.get(name, 0) + coefficient
  for first, second, coefficient in compiled.quadratic:
    left = mapping[first]
    right = mapping[second]
    if left is None or right is None or not coefficient:
      continue
    if left == right:
      linear[left] = linear.get(left, 0) + coefficient
    else:
      pair = tuple(sorted((left, right)))
      quadratic[pair] = quadratic.get(pair, 0) + coefficient
  return compiled.offset


def diagonal_multiplier_tile(
  first_bits: int,
  second_bits: int,
) -> ArithmeticRelationTile:
  """Compose checked diagonal transitions into a rectangular multiplier.

  This first construction deliberately retains all edge carries and local
  witnesses.  For ``m<=4`` it is a solver-free proof of the diagonal
  recurrence; boundary elimination is a separate coefficient optimization.
  """

  if first_bits <= 0 or second_bits <= 0:
    raise ValueError("factor widths must be positive")
  m = min(first_bits, second_bits)
  base = diagonal_multiplication_transition_tile(m)
  relation = DiagonalMultiplicationTransition(m)
  columns = first_bits + second_bits
  first_names = tuple(f"a{bit}" for bit in range(first_bits))
  second_names = tuple(f"b{bit}" for bit in range(second_bits))
  product_names = tuple(f"p{bit}" for bit in range(columns))
  carry_names = tuple(
    f"__carry{boundary}.b{bit}"
    for boundary in range(1, columns)
    for bit in range(relation.carry_bits)
  )
  local_names = tuple(
    f"__diag{column}.q{coordinate}"
    for column in range(columns)
    for coordinate in range(base.local_auxiliaries)
  )
  semantic = first_names + second_names + product_names
  variables = semantic + carry_names + local_names
  position = {name: index for index, name in enumerate(variables)}
  offset = 0
  linear: dict[str, int] = {}
  quadratic: dict[tuple[str, str], int] = {}
  for column in range(columns):
    pairs = [
      (left, column - left)
      for left in range(first_bits)
      if 0 <= column - left < second_bits
    ]
    pairs.extend([None] * (m - len(pairs)))
    mapping: list[str | None] = []
    mapping.extend(
      None if pair is None else first_names[pair[0]] for pair in pairs
    )
    mapping.extend(
      None if pair is None else second_names[pair[1]] for pair in pairs
    )
    mapping.append(product_names[column])
    mapping.extend(
      None if column == 0 else f"__carry{column}.b{bit}"
      for bit in range(relation.carry_bits)
    )
    mapping.extend(
      None if column == columns - 1 else f"__carry{column + 1}.b{bit}"
      for bit in range(relation.carry_bits)
    )
    mapping.extend(
      f"__diag{column}.q{coordinate}"
      for coordinate in range(base.local_auxiliaries)
    )
    offset += _add_named_certificate(
      base.qubo, mapping, linear, quadratic
    )
  compiled = CompiledGeneralizedGateQubo(
    variables,
    len(semantic),
    len(variables) - len(semantic),
    offset,
    tuple(linear.get(name, 0) for name in variables),
    tuple(
      (position[first], position[second], coefficient)
      for (first, second), coefficient in sorted(
        quadratic.items(), key=lambda item: tuple(map(position.get, item[0]))
      )
      if coefficient
    ),
  )

  def predicate(values):
    first = sum(values[name] << bit for bit, name in enumerate(first_names))
    second = sum(values[name] << bit for bit, name in enumerate(second_names))
    product = sum(values[name] << bit for bit, name in enumerate(product_names))
    return first * second == product

  return ArithmeticRelationTile(
    f"diagonal-multiplier-{first_bits}x{second_bits}",
    first_names + second_names,
    product_names,
    tuple(
      f"column {column}: carry + partial products = p{column} + 2*carry'"
      for column in range(columns)
    ),
    compiled,
    predicate,
    (
      "sum of exact nonnegative diagonal transition certificates; "
      f"internal variables={compiled.auxiliary_variables}"
    ),
  )


def diagonal_multiplier_witness(
  first_bits: int,
  second_bits: int,
  first: int,
  second: int,
) -> dict[str, int]:
  """Return the checked carry/local witness for one valid product row."""

  m = min(first_bits, second_bits)
  if m > 4:
    raise ValueError("checked diagonal witnesses currently cover m<=4")
  trace = diagonal_carry_trace(
    first_bits, second_bits, first, second
  )
  result: dict[str, int] = {}
  carry_bits = DiagonalMultiplicationTransition(m).carry_bits
  for boundary in range(1, first_bits + second_bits):
    carry = trace[boundary][0]
    for bit in range(carry_bits):
      result[f"__carry{boundary}.b{bit}"] = (
        carry >> (carry_bits - 1 - bit)
      ) & 1
  for column in range(first_bits + second_bits):
    pairs = [
      (left, column - left)
      for left in range(first_bits)
      if 0 <= column - left < second_bits
    ]
    pairs.extend([None] * (m - len(pairs)))
    products = [
      0 if pair is None else (
        ((first >> pair[0]) & 1) * ((second >> pair[1]) & 1)
      )
      for pair in pairs
    ]
    selected = (
      () if m == 1 else
      (0,) if m == 2 else
      (1, 2) if m == 3 else
      (1, 2, 0)
    )
    for coordinate, product_index in enumerate(selected):
      result[f"__diag{column}.q{coordinate}"] = products[product_index]
  return result


def diagonal_carry_trace(
  first_bits: int,
  second_bits: int,
  first: int,
  second: int,
) -> tuple[tuple[int, int, int], ...]:
  """Return ``(carry_in, output_bit, carry_out)`` for every product column."""

  if first_bits <= 0 or second_bits <= 0:
    raise ValueError("factor widths must be positive")
  if not 0 <= first < 1 << first_bits:
    raise ValueError("first factor is outside its declared width")
  if not 0 <= second < 1 << second_bits:
    raise ValueError("second factor is outside its declared width")
  carry = 0
  trace = []
  for column in range(first_bits + second_bits):
    incoming = carry
    total = carry + sum(
      ((first >> left_bit) & 1) * ((second >> right_bit) & 1)
      for left_bit in range(first_bits)
      for right_bit in (column - left_bit,)
      if 0 <= right_bit < second_bits
    )
    output = total & 1
    carry = total >> 1
    trace.append((incoming, output, carry))
  if carry != 0:
    raise AssertionError("the declared product width did not flush the carry")
  return tuple(trace)

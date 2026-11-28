"""Solver-free QUBOs for sums of Boolean products.

For Boolean pairs ``(a_r, b_r)`` and a binary output ``Y``, this module
constructs an ideal QUBO for

``sum(a_r * b_r) == Y``.

The construction witnesses every product except the final one.  If

``L = sum(z_r) - Y``,

the three-variable selector

``2*L**2 + (2*c + 2*d - 1)*L + c*d``

is nonnegative on every integer ``L`` and Boolean ``c,d``.  It vanishes
exactly when ``L + c*d == 0``.  Adding the standard nonnegative AND penalties
for ``z_r = a_r*b_r`` therefore gives an exact construction with ``t-1``
auxiliaries for ``t`` products.

This is a coefficient formula, not a SAT/LP synthesis procedure.  Its running
time and output size are polynomial in ``t``.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
from typing import Sequence

from .atom_qubo import evaluate_qubo, qubo_coefficient_count, qubo_features


__all__ = [
  "ProductSumQuboEncoding",
  "ProductSumTradeCliqueCertificate",
  "five_product_trade_clique_certificate",
  "four_product_trade_clique_certificate",
  "make_product_sum_relation",
  "product_sum_qubo",
  "six_product_trade_clique_certificate",
  "verify_product_sum_trade_clique",
  "verify_product_sum_qubo",
]


def _pair_position(variable_count: int, first: int, second: int) -> int:
  if first == second:
    raise ValueError("a pair term needs two distinct variables")
  if first > second:
    first, second = second, first
  return (
    1 + variable_count
    + first * (2 * variable_count - first - 1) // 2
    + second - first - 1
  )


@dataclass(frozen=True)
class ProductSumQuboEncoding:
  """A direct ideal QUBO in constant/linear/lexicographic-pair order.

  Semantic variables are ordered

  ``a_0,b_0,a_1,b_1,...,a_(t-1),b_(t-1),y_msb,...,y_lsb``.

  They are followed by the witnesses
  ``z_0,...,z_(t-2)``, where ``z_r=a_r*b_r``.  The final product is handled
  directly by the selector polynomial and has no witness.
  """

  term_count: int
  output_bits: int
  semantic_count: int
  auxiliary_count: int
  coefficients: tuple[int, ...]
  message: str = ""

  @property
  def variable_count(self) -> int:
    return self.semantic_count + self.auxiliary_count

  def witness(self, semantic: Sequence[int | bool]) -> tuple[int, ...]:
    """Return the canonical zero-energy auxiliary assignment."""

    if len(semantic) != self.semantic_count:
      raise ValueError(f"expected {self.semantic_count} semantic bits")
    return tuple(
      int(semantic[2 * term]) * int(semantic[2 * term + 1])
      for term in range(self.term_count - 1)
    )

  def energy(
      self,
      semantic: Sequence[int | bool],
      auxiliary: Sequence[int | bool],
  ) -> int:
    """Evaluate the QUBO on one lifted Boolean row."""

    if len(semantic) != self.semantic_count:
      raise ValueError(f"expected {self.semantic_count} semantic bits")
    if len(auxiliary) != self.auxiliary_count:
      raise ValueError(f"expected {self.auxiliary_count} auxiliary bits")
    return evaluate_qubo(self.coefficients, tuple(semantic) + tuple(auxiliary))


@dataclass(frozen=True)
class ProductSumTradeCliqueCertificate:
  """A coefficient-free pair-syndrome clique lower-bound certificate.

  A vertex is a pair of satisfying semantic rows.  For each pair of vertices,
  ``invalid_sides`` contains four rows with the same constant, linear, and
  quadratic moments as their four-row union, but with at least one false row.
  The octahedral all-width identity forces the two pair syndromes to differ.
  A clique of size ``q`` therefore needs at least ``ceil(log2(q))`` auxiliary
  bits.
  """

  vertices: tuple[tuple[int, int], ...]
  invalid_sides: tuple[tuple[int, int, int, int], ...]

  @property
  def auxiliary_lower_bound(self) -> int:
    return (len(self.vertices) - 1).bit_length()


def make_product_sum_relation(term_count: int):
  """Return the Boolean graph relation ``sum(a_r*b_r) == Y``."""

  if term_count <= 0:
    raise ValueError("term_count must be positive")
  output_bits = term_count.bit_length()
  semantic_count = 2 * term_count + output_bits

  def relation(*values: int | bool) -> bool:
    if len(values) != semantic_count:
      raise TypeError(f"expected {semantic_count} arguments, got {len(values)}")
    products = sum(
      int(values[2 * term]) * int(values[2 * term + 1])
      for term in range(term_count)
    )
    output = sum(
      int(bit) << shift
      for bit, shift in zip(
        values[2 * term_count:],
        reversed(range(output_bits)),
      )
    )
    return products == output

  return relation


def product_sum_qubo(term_count: int) -> ProductSumQuboEncoding:
  """Construct ``sum(a_r*b_r) == Y`` using exactly ``term_count-1`` auxiliaries.

  The returned coefficient vector is generated directly over the integers.
  No truth-table masks, SAT solver, LP solver, or floating-point arithmetic
  are used.
  """

  if term_count <= 0:
    raise ValueError("term_count must be positive")
  output_bits = term_count.bit_length()
  semantic_count = 2 * term_count + output_bits
  auxiliary_count = term_count - 1
  variable_count = semantic_count + auxiliary_count
  coefficients = [0] * qubo_coefficient_count(variable_count)

  def add_linear(variable: int, coefficient: int) -> None:
    coefficients[1 + variable] += coefficient

  def add_pair(first: int, second: int, coefficient: int) -> None:
    if first == second:
      add_linear(first, coefficient)
    else:
      coefficients[_pair_position(
        variable_count, first, second
      )] += coefficient

  # L = sum(z_r) - Y.
  linear_form = [0] * variable_count
  output_start = 2 * term_count
  for coordinate in range(output_bits):
    shift = output_bits - 1 - coordinate
    linear_form[output_start + coordinate] = -(1 << shift)
  for auxiliary in range(auxiliary_count):
    linear_form[semantic_count + auxiliary] = 1

  # 2*L**2-L, reduced with x**2=x on the Boolean cube.
  for variable, coefficient in enumerate(linear_form):
    add_linear(variable, 2 * coefficient * coefficient - coefficient)
  for first in range(variable_count):
    for second in range(first + 1, variable_count):
      add_pair(
        first,
        second,
        4 * linear_form[first] * linear_form[second],
      )

  # 2*L*(c+d) + c*d for the final, unwitnessed product c*d.
  c = 2 * (term_count - 1)
  d = c + 1
  for variable, coefficient in enumerate(linear_form):
    if coefficient:
      add_pair(variable, c, 2 * coefficient)
      add_pair(variable, d, 2 * coefficient)
  add_pair(c, d, 1)

  # Exact nonnegative AND penalties for the witnessed products:
  # ab - 2az - 2bz + 3z.
  for term in range(auxiliary_count):
    a = 2 * term
    b = a + 1
    z = semantic_count + term
    add_pair(a, b, 1)
    add_pair(a, z, -2)
    add_pair(b, z, -2)
    add_linear(z, 3)

  return ProductSumQuboEncoding(
    term_count=term_count,
    output_bits=output_bits,
    semantic_count=semantic_count,
    auxiliary_count=auxiliary_count,
    coefficients=tuple(coefficients),
    message=(
      "exact nonnegative product-sum selector construction; "
      f"auxiliaries={term_count}-1={auxiliary_count}"
    ),
  )


def four_product_trade_clique_certificate(
) -> ProductSumTradeCliqueCertificate:
  """Return a human-size K5 certificate proving three auxiliaries necessary."""

  return _make_trade_clique_certificate(4, (
      (8, 800),
      (1449, 1665),
      (449, 745),
      (1121, 1865),
      (1274, 2002),
  ))


def five_product_trade_clique_certificate(
) -> ProductSumTradeCliqueCertificate:
  """Return a K9 certificate proving four auxiliaries necessary."""

  return _make_trade_clique_certificate(5, (
    (0, 3240),
    (89, 3313),
    (353, 3529),
    (401, 3385),
    (1553, 2745),
    (5305, 6161),
    (890, 4050),
    (4858, 7762),
    (5018, 7986),
  ))


def six_product_trade_clique_certificate(
) -> ProductSumTradeCliqueCertificate:
  """Return a K17 certificate proving five auxiliaries necessary."""

  return _make_trade_clique_certificate(6, (
    (0, 12968),
    (89, 13041),
    (353, 13257),
    (401, 13113),
    (1553, 13497),
    (6161, 10937),
    (21177, 24593),
    (1402, 14290),
    (3482, 16178),
    (3554, 16202),
    (7258, 12018),
    (19194, 30802),
    (20066, 31946),
    (20354, 32042),
    (21370, 25042),
    (22258, 25690),
    (19963, 32595),
  ))


def _make_trade_clique_certificate(
    term_count: int,
    vertices: Sequence[tuple[int, int]],
) -> ProductSumTradeCliqueCertificate:
  from .trade_qubo import octahedral_invalid_trade_side

  input_count = 2 * term_count + term_count.bit_length()
  relation = make_product_sum_relation(term_count)
  normalized = tuple(tuple(sorted(vertex)) for vertex in vertices)
  invalid_sides = []
  for first, second in combinations(range(len(normalized)), 2):
    zero_side = tuple(sorted(normalized[first] + normalized[second]))
    invalid = octahedral_invalid_trade_side(
      relation, input_count, zero_side
    )
    if invalid is None:
      raise AssertionError(
        f"vertices {first} and {second} are not trade-adjacent"
      )
    invalid_sides.append(invalid)
  return ProductSumTradeCliqueCertificate(
    normalized, tuple(invalid_sides)
  )


def verify_product_sum_trade_clique(
    term_count: int,
    certificate: ProductSumTradeCliqueCertificate,
) -> tuple[bool, str]:
  """Verify a pair-syndrome clique using exact integer moment identities."""

  relation = make_product_sum_relation(term_count)
  input_count = 2 * term_count + term_count.bit_length()
  limit = 1 << input_count

  def row_bits(row: int) -> tuple[int, ...]:
    return tuple(
      (row >> shift) & 1 for shift in reversed(range(input_count))
    )

  vertices = certificate.vertices
  if any(
      len(vertex) != 2
      or vertex[0] == vertex[1]
      or not all(0 <= row < limit for row in vertex)
      for vertex in vertices
  ):
    return False, "a clique vertex is not a pair of distinct semantic rows"
  if len(set(vertices)) != len(vertices):
    return False, "clique vertices are not unique"
  for vertex in vertices:
    if not all(relation(*row_bits(row)) for row in vertex):
      return False, f"vertex {vertex} contains a false semantic row"

  pairs = tuple(combinations(range(len(vertices)), 2))
  if len(certificate.invalid_sides) != len(pairs):
    return False, "one invalid trade side is required per clique edge"
  for (first, second), invalid_side in zip(
      pairs, certificate.invalid_sides
  ):
    zero_side = tuple(sorted(vertices[first] + vertices[second]))
    if len(set(zero_side)) != 4:
      return False, "two clique vertices do not form four distinct rows"
    if (
        len(invalid_side) != 4
        or len(set(invalid_side)) != 4
        or not all(0 <= row < limit for row in invalid_side)
    ):
      return False, "an invalid trade side is malformed"
    if all(relation(*row_bits(row)) for row in invalid_side):
      return False, "an alleged invalid trade side is wholly valid"
    zero_moments = tuple(map(sum, zip(*(
      qubo_features(row_bits(row)) for row in zero_side
    ))))
    invalid_moments = tuple(map(sum, zip(*(
      qubo_features(row_bits(row)) for row in invalid_side
    ))))
    if zero_moments != invalid_moments:
      return False, "a clique edge is not an exact quadratic moment trade"
  return (
    True,
    f"verified K{len(vertices)} pair-syndrome clique; "
    f"auxiliaries >= {certificate.auxiliary_lower_bound}",
  )


def verify_product_sum_qubo(
    encoding: ProductSumQuboEncoding,
    *,
    exhaustive: bool = True,
) -> tuple[bool, str]:
  """Verify the construction algebraically and, optionally, exhaustively."""

  expected = product_sum_qubo(encoding.term_count)
  if encoding != expected:
    return False, "encoding does not match the direct coefficient formula"
  # The selector proof reduces to three cases for s=c+d.
  for c in (0, 1):
    for d in (0, 1):
      zeros = []
      for level in range(-encoding.term_count - 1, encoding.term_count + 2):
        value = (
          2 * level * level + (2 * c + 2 * d - 1) * level + c * d
        )
        if value < 0:
          return False, "selector became negative"
        if value == 0:
          zeros.append(level)
      if zeros != [-c * d]:
        return False, "selector has the wrong integer zero set"
  if not exhaustive:
    return True, "algebraic selector and coefficient formula verified"

  relation = make_product_sum_relation(encoding.term_count)
  for semantic_row in range(1 << encoding.semantic_count):
    semantic = tuple(
      (semantic_row >> shift) & 1
      for shift in reversed(range(encoding.semantic_count))
    )
    valid = relation(*semantic)
    minimum = None
    for auxiliary_row in range(1 << encoding.auxiliary_count):
      auxiliary = tuple(
        (auxiliary_row >> shift) & 1
        for shift in reversed(range(encoding.auxiliary_count))
      )
      energy = encoding.energy(semantic, auxiliary)
      if energy < 0:
        return False, f"negative energy on row {semantic + auxiliary}"
      minimum = energy if minimum is None else min(minimum, energy)
    if (minimum == 0) != valid:
      return False, f"wrong projected zero set on semantic row {semantic}"
    if valid and encoding.energy(semantic, encoding.witness(semantic)) != 0:
      return False, f"canonical witness is not zero on row {semantic}"
  return True, "exhaustive ideal-QUBO verification passed"

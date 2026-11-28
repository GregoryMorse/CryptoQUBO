"""Exact lower-bound certificates for direct multiplication in ``GF(2^4)``.

The semantic relation contains twelve Boolean variables:

``(x0,x1,x2,x3, y0,y1,y2,y3, z0,z1,z2,z3)``

and is true exactly when ``z = x*y`` in the AES tower basis used by
``sat_qubo.aes_qubo``.  There are 256 satisfying rows.

The relation has a human-size pair-syndrome clique certificate.  Each clique
vertex is a pair of satisfying rows.  The union of any two vertices is one
side of an octahedral quadratic-moment trade whose other side contains a
false row.  The all-width octahedral identity therefore forces the two pair
syndromes to be different.  A ``K8`` needs eight colors, and ``m`` auxiliary
bits provide only ``2**m`` colors, proving that every ideal direct QUBO needs
at least three auxiliaries.

This is a true lower bound for arbitrary real QUBO coefficients and arbitrary
Boolean auxiliary functions.  It is not merely a local-atom or Gaussian-facet
ansatz result.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations, product
from typing import Sequence

from .atom_qubo import qubo_features
from .gf2_inversion_qubo import (
  _mul_gf2_2_gadget_witnesses,
  mul_gf2_4_bits,
)
from .trade_qubo import (
  octahedral_invalid_trade_side,
  octahedral_trade_hyperedges,
)


__all__ = [
  "GF2MultiplicationTradeCliqueCertificate",
  "make_mul_gf2_4_relation",
  "mul_gf2_4_composed_auxiliary_names",
  "mul_gf2_4_composed_witness_trace",
  "mul_gf2_4_integer",
  "mul_gf2_4_trade_calibration",
  "mul_gf2_4_trade_clique_certificate",
  "verify_mul_gf2_4_trade_clique",
]


_MUL_GF2_4_K8_VERTICES = (
  (0, 573),
  (3432, 3925),
  (2247, 2810),
  (1455, 1938),
  (1161, 1716),
  (2529, 3036),
  (3150, 3699),
  (294, 795),
)


def _bits_to_integer(bits: Sequence[int | bool]) -> int:
  result = 0
  for bit in bits:
    result = (result << 1) | int(bit)
  return result


def _integer_to_bits(value: int, width: int) -> tuple[int, ...]:
  return tuple((value >> shift) & 1 for shift in reversed(range(width)))


def mul_gf2_4_integer(first: int, second: int) -> int:
  """Multiply two integers in ``0..15`` using the repository tower basis."""

  if not 0 <= first < 16 or not 0 <= second < 16:
    raise ValueError("GF(2^4) integer operands must lie in 0..15")
  return _bits_to_integer(mul_gf2_4_bits(
    _integer_to_bits(first, 4),
    _integer_to_bits(second, 4),
  ))


def make_mul_gf2_4_relation():
  """Return the twelve-variable graph predicate ``z == x*y``."""

  def relation(*values: int | bool) -> bool:
    if len(values) != 12:
      raise TypeError(f"expected 12 arguments, got {len(values)}")
    return tuple(map(int, values[8:])) == mul_gf2_4_bits(
      values[:4], values[4:8]
    )

  return relation


def mul_gf2_4_composed_auxiliary_names() -> tuple[str, ...]:
  """Return the deterministic 20-column recursive-composition trace order."""

  return (
    *(f"gadget_{index}" for index in range(6)),
    "cross_x_0", "cross_x_1", "cross_y_0", "cross_y_1",
    "mixed_0", "mixed_1",
    "low_0", "low_1",
    "high_0", "high_1",
    "output_q_0", "output_q_1", "output_q_2", "output_q_3",
  )


def mul_gf2_4_composed_witness_trace(
    *values: int | bool,
) -> tuple[int, ...]:
  """Return every auxiliary bit in the exact recursive construction.

  The first six values are the private witnesses of the three checked-in
  ``GF(2^2)`` atoms.  The remaining fourteen values are the four input-XOR
  quotient bits, six atom-output wires, and four final output-XOR quotient
  bits.  Unlike the historical six-column seed, this is a complete direct
  witness trace.
  """

  if len(values) != 12:
    raise TypeError(f"expected 12 arguments, got {len(values)}")
  semantic = tuple(map(int, values))
  first, second, output = (
    semantic[:4], semantic[4:8], semantic[8:]
  )
  if tuple(mul_gf2_4_bits(first, second)) != output:
    raise ValueError("the composed trace is defined only on valid rows")

  def mul2(left: Sequence[int], right: Sequence[int]) -> tuple[int, int]:
    x0, x1 = left
    y0, y1 = right
    return (
      int((x1 & y1) ^ (x1 & y0) ^ (x0 & y1)),
      int((x1 & y0) ^ (x0 & y1) ^ (x0 & y0)),
    )

  cross_left = (
    first[2] ^ first[0],
    first[3] ^ first[1],
  )
  cross_right = (
    second[2] ^ second[0],
    second[3] ^ second[1],
  )
  mixed = mul2(cross_left, cross_right)
  low = mul2(first[:2], second[:2])
  high = mul2(first[2:], second[2:])
  witnesses = (
    *_mul_gf2_2_gadget_witnesses(cross_left, cross_right, mixed),
    *_mul_gf2_2_gadget_witnesses(first[:2], second[:2], low),
    *_mul_gf2_2_gadget_witnesses(first[2:], second[2:], high),
  )
  input_quotients = (
    first[2] & first[0],
    first[3] & first[1],
    second[2] & second[0],
    second[3] & second[1],
  )
  output_quotients = (
    (low[0] + mixed[1] + mixed[0] - output[0]) // 2,
    (low[1] + mixed[0] - output[1]) // 2,
    (high[0] + mixed[1] + mixed[0] - output[2]) // 2,
    (high[1] + mixed[0] - output[3]) // 2,
  )
  result = (
    *witnesses,
    *input_quotients,
    *mixed,
    *low,
    *high,
    *output_quotients,
  )
  if len(result) != len(mul_gf2_4_composed_auxiliary_names()):
    raise AssertionError("the composed multiplication trace changed width")
  if any(value not in (0, 1) for value in result):
    raise AssertionError("the composed multiplication trace is not Boolean")
  return tuple(map(int, result))


@dataclass(frozen=True)
class GF2MultiplicationTradeCliqueCertificate:
  """A pair-syndrome clique proving an auxiliary lower bound."""

  vertices: tuple[tuple[int, int], ...]
  invalid_sides: tuple[tuple[int, int, int, int], ...]

  @property
  def auxiliary_lower_bound(self) -> int:
    return (len(self.vertices) - 1).bit_length()


def mul_gf2_4_trade_clique_certificate(
) -> GF2MultiplicationTradeCliqueCertificate:
  """Return the exact ``K8`` certificate proving ``m >= 3``."""

  relation = make_mul_gf2_4_relation()
  invalid_sides = []
  for first, second in combinations(range(len(_MUL_GF2_4_K8_VERTICES)), 2):
    zero_side = tuple(sorted(
      _MUL_GF2_4_K8_VERTICES[first]
      + _MUL_GF2_4_K8_VERTICES[second]
    ))
    invalid = octahedral_invalid_trade_side(relation, 12, zero_side)
    if invalid is None:
      raise AssertionError(
        f"K8 vertices {first} and {second} are not trade-adjacent"
      )
    invalid_sides.append(invalid)
  return GF2MultiplicationTradeCliqueCertificate(
    _MUL_GF2_4_K8_VERTICES,
    tuple(invalid_sides),
  )


def verify_mul_gf2_4_trade_clique(
    certificate: GF2MultiplicationTradeCliqueCertificate | None = None,
) -> tuple[bool, str]:
  """Verify every moment identity in the direct multiplication ``K8``."""

  if certificate is None:
    certificate = mul_gf2_4_trade_clique_certificate()
  relation = make_mul_gf2_4_relation()
  vertices = certificate.vertices
  if any(
      len(vertex) != 2
      or vertex[0] == vertex[1]
      or any(not 0 <= row < 1 << 12 for row in vertex)
      for vertex in vertices
  ):
    return False, "a clique vertex is not a pair of distinct semantic rows"
  if len(set(vertices)) != len(vertices):
    return False, "clique vertices are not unique"
  for vertex in vertices:
    if not all(relation(*_integer_to_bits(row, 12)) for row in vertex):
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
        or any(not 0 <= row < 1 << 12 for row in invalid_side)
    ):
      return False, "an invalid trade side is malformed"
    if all(relation(*_integer_to_bits(row, 12)) for row in invalid_side):
      return False, "an alleged invalid trade side is wholly valid"
    zero_moments = tuple(map(sum, zip(*(
      qubo_features(_integer_to_bits(row, 12)) for row in zero_side
    ))))
    invalid_moments = tuple(map(sum, zip(*(
      qubo_features(_integer_to_bits(row, 12)) for row in invalid_side
    ))))
    if zero_moments != invalid_moments:
      return False, "a clique edge is not an exact quadratic moment trade"
  return (
    True,
    "verified K8 pair-syndrome clique; every direct ideal QUBO needs "
    "at least three auxiliaries",
  )


def mul_gf2_4_trade_calibration() -> dict[str, int | str]:
  """Return solver-free exact facts about the octahedral trade layer."""

  relation = make_mul_gf2_4_relation()
  table = tuple(
    relation(*bits) for bits in product((0, 1), repeat=12)
  )
  certificate = mul_gf2_4_trade_clique_certificate()
  verified, message = verify_mul_gf2_4_trade_clique(certificate)
  if not verified:
    raise AssertionError(message)
  return {
    "semantic_variables": 12,
    "true_rows": sum(table),
    "hyperedges": len(octahedral_trade_hyperedges(table, 12)),
    "clique_size": len(certificate.vertices),
    "auxiliary_lower_bound": certificate.auxiliary_lower_bound,
    "status": "proved",
  }

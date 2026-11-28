"""Exact QUBO certificates for inversion in the AES tower-field basis.

The public CryptoQUBO implementation builds ``GF(2^8)`` inversion recursively
from ``GF(2^2)`` multiplication and ``GF(2^4)`` inversion gadgets.  This
module also exposes the complete inversion graphs as ordinary Boolean
relations, so they can be attacked directly by the coefficient-free trade and
atom synthesizers.

The checked-in ``GF(2^4)`` certificate is globally auxiliary-minimal:

* one explicit octahedral moment trade proves that zero auxiliaries cannot
  expose the graph;
* the returned integer QUBO exposes it with one auxiliary;
* exhaustive verification covers all ``2**9`` lifted rows.

Its maximum absolute coefficient is 38, improving the earlier coefficient-75
certificate while retaining the same auxiliary Boolean function.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import product
from typing import Callable, Sequence

from .atom_qubo import evaluate_qubo, qubo_features
from .trade_qubo import (
  find_trade_syndrome_coloring,
  octahedral_invalid_trade_side,
  octahedral_trade_hyperedges,
)


__all__ = [
  "GF2InversionQuboEncoding",
  "make_gf2_inversion_relation",
  "mul_gf2_4_bits",
  "modinv_gf2_4_auxiliary_bit",
  "modinv_gf2_4_permutation",
  "modinv_gf2_4_qubo",
  "modinv_gf2_4_zero_auxiliary_trade_certificate",
  "modinv_gf2_8_permutation",
  "modinv_gf2_8_gadget_witness_trace",
  "modinv_gf2_8_tower_trace",
  "modinv_gf2_8_quadratic_trade_auxiliary",
  "modinv_gf2_8_quadratic_trade_monomials",
  "modinv_gf2_8_trade_calibration",
  "verify_gf2_inversion_qubo",
  "verify_modinv_gf2_4_minimality_certificate",
]


# Constant, nine linear terms, then all lexicographic pairs.  Semantic
# variables are x0,x1,x2,x3,y0,y1,y2,y3 followed by the auxiliary s.
_MODINV_GF2_4_COEFFICIENTS = (
  10,
  -3, -9, 36, 35, -7, -3, 32, -3, -10,
  35, -26, -22, 38, 8, -38, -3,
  38, -12, -14, 21, 3, -27, 2,
  38, 17, -38, -17, 16, 0,
  -16, -31, -7, 9, -6,
  -34, 19, -19, 3,
  38, -5, 1,
  9, 5,
  38,
  38,
)

# A pure-quadratic ANF solution of every one-bit modinv_gf2_8 octahedral
# syndrome equation.  Indices refer to the 16 semantic bits
# x0,...,x7,y0,...,y7.  Gaussian elimination proves that degree one is
# impossible and returns this degree-two solution.
_MODINV_GF2_8_QUADRATIC_TRADE_MONOMIALS = (
  (3, 15),
  (5, 8), (5, 10), (5, 15),
  (7, 8), (7, 9), (7, 10), (7, 11),
  (7, 12), (7, 13), (7, 14), (7, 15),
  (9, 10), (9, 11), (9, 13), (9, 14), (9, 15),
  (11, 14),
  (12, 13),
  (13, 14), (13, 15),
)


def _bits_to_integer(bits: Sequence[int | bool]) -> int:
  value = 0
  for bit in bits:
    value = (value << 1) | int(bit)
  return value


def _xor(first: Sequence[int], second: Sequence[int]) -> list[int]:
  if len(first) != len(second):
    raise ValueError("XOR vectors must have equal length")
  return [int(left) ^ int(right) for left, right in zip(first, second)]


def _scale_gf2_2(value: Sequence[int]) -> list[int]:
  return [value[1] ^ value[0], value[0]]


def _square_gf2_2(value: Sequence[int]) -> list[int]:
  return [value[1], value[0]]


def _square_scale_gf2_2(value: Sequence[int]) -> list[int]:
  return [value[1], value[1] ^ value[0]]


def _square_scale_gf2_4(value: Sequence[int]) -> list[int]:
  return (
    _square_scale_gf2_2(_square_gf2_2(value[:2]))
    + _square_gf2_2(_xor(value[2:], value[:2]))
  )


def _mul_gf2_2(first: Sequence[int], second: Sequence[int]) -> list[int]:
  x0, x1 = first
  y0, y1 = second
  return [
    (x1 & y1) ^ (x1 & y0) ^ (x0 & y1),
    (x1 & y0) ^ (x0 & y1) ^ (x0 & y0),
  ]


def _mul_gf2_2_gadget_witnesses(
    first: Sequence[int],
    second: Sequence[int],
    output: Sequence[int],
) -> tuple[int, int]:
  """Evaluate the two witnesses in the checked-in ``GF(2^2)`` gadget."""

  a, b, c, d, e, f = (*first, *second, *output)
  return (
    int(
      ((1 - a) & b & (1 - c) & d & e & (1 - f))
      | (a & (1 - b) & (1 - c) & d & e & f)
      | (a & b & (1 - c) & d & (1 - e) & f)
    ),
    int(
      (a & (1 - b) & c & (1 - d) & (1 - e) & f)
      | (a & (1 - b) & (1 - c) & d & e & f)
      | (a & (1 - b) & (1 - c) & (1 - d) & (1 - e) & (1 - f))
      | (a & b & (1 - c) & d & (1 - e) & f)
    ),
  )


def _mul_gf2_4_traced(
    first: Sequence[int],
    second: Sequence[int],
) -> tuple[list[int], tuple[int, ...]]:
  """Return a product and the six local gadget-witness values used for it."""

  mixed_first = _xor(first[2:], first[:2])
  mixed_second = _xor(second[2:], second[:2])
  mixed = _mul_gf2_2(mixed_first, mixed_second)
  witnesses = list(
    _mul_gf2_2_gadget_witnesses(mixed_first, mixed_second, mixed)
  )
  scaled_mixed = _scale_gf2_2(mixed)
  low = _mul_gf2_2(first[:2], second[:2])
  witnesses.extend(_mul_gf2_2_gadget_witnesses(
    first[:2], second[:2], low
  ))
  high = _mul_gf2_2(first[2:], second[2:])
  witnesses.extend(_mul_gf2_2_gadget_witnesses(
    first[2:], second[2:], high
  ))
  return (
    _xor(low, scaled_mixed) + _xor(high, scaled_mixed),
    tuple(witnesses),
  )


def _mul_gf2_4(first: Sequence[int], second: Sequence[int]) -> list[int]:
  mixed = _mul_gf2_2(
    _xor(first[2:], first[:2]),
    _xor(second[2:], second[:2]),
  )
  mixed = _scale_gf2_2(mixed)
  low = _mul_gf2_2(first[:2], second[:2])
  high = _mul_gf2_2(first[2:], second[2:])
  return _xor(low, mixed) + _xor(high, mixed)


def mul_gf2_4_bits(
    first: Sequence[int | bool],
    second: Sequence[int | bool],
) -> tuple[int, int, int, int]:
  """Multiply two four-bit tower-basis field elements.

  The coordinates use the same big-endian convention as the original
  :func:`sat_qubo.aes_qubo.mul_gf2_4` implementation.
  """

  if len(first) != 4 or len(second) != 4:
    raise ValueError("GF(2^4) operands must contain four bits")
  operands = tuple(map(int, first)), tuple(map(int, second))
  if any(bit not in (0, 1) for operand in operands for bit in operand):
    raise ValueError("GF(2^4) operands must be Boolean")
  return tuple(_mul_gf2_4(*operands))  # type: ignore[return-value]


def _modinv_gf2_4_bits(value: Sequence[int]) -> list[int]:
  x0, x1, x2, x3 = value
  return [
    x2 ^ (x0 & x2) ^ (x0 & x3) ^ (x1 & x3) ^ (x1 & x2 & x3),
    x2 ^ x3 ^ (x0 & x3) ^ (x1 & x3) ^ (x0 & x2 & x3),
    x0 ^ (x0 & x2) ^ (x1 & x2) ^ (x1 & x3) ^ (x0 & x1 & x3),
    x0 ^ x1 ^ (x1 & x2) ^ (x0 & x1 & x2) ^ (x1 & x3),
  ]


def _modinv_gf2_8_bits(value: Sequence[int]) -> list[int]:
  mixed = _mul_gf2_4(value[4:], value[:4])
  mixed = _modinv_gf2_4_bits(_xor(
    _square_scale_gf2_4(_xor(value[4:], value[:4])),
    mixed,
  ))
  first = _mul_gf2_4(mixed, value[4:])
  second = _mul_gf2_4(mixed, value[:4])
  return first + second


def modinv_gf2_8_tower_trace(
    value: Sequence[int | bool],
) -> tuple[tuple[int, int, int, int], ...]:
  """Return ``(product, inverse_input, inverse_output)`` internal nibbles."""

  if len(value) != 8:
    raise ValueError("GF(2^8) values must contain eight bits")
  bits = tuple(map(int, value))
  if any(bit not in (0, 1) for bit in bits):
    raise ValueError("GF(2^8) values must be Boolean")
  product_bits = _mul_gf2_4(bits[4:], bits[:4])
  inverse_input = _xor(
    _square_scale_gf2_4(_xor(bits[4:], bits[:4])),
    product_bits,
  )
  inverse_output = _modinv_gf2_4_bits(inverse_input)
  return tuple(
    tuple(nibble) for nibble in (
      product_bits, inverse_input, inverse_output
    )
  )  # type: ignore[return-value]


def modinv_gf2_8_gadget_witness_trace(
    value: Sequence[int | bool],
) -> tuple[int, ...]:
  """Return the 19 hidden witnesses used by the recursive public compiler.

  The order is six witnesses for each of the three ``GF(2^4)``
  multiplications, followed by the one witness of the intervening
  ``GF(2^4)`` inverse.  These are Boolean functions of the original byte and
  are useful as a structured direct-witness family; they do not include
  intermediate logical outputs or XOR parity witnesses.
  """

  if len(value) != 8:
    raise ValueError("GF(2^8) values must contain eight bits")
  bits = tuple(map(int, value))
  if any(bit not in (0, 1) for bit in bits):
    raise ValueError("GF(2^8) values must be Boolean")

  product_bits, first_witnesses = _mul_gf2_4_traced(
    bits[4:], bits[:4]
  )
  inverse_input = _xor(
    _square_scale_gf2_4(_xor(bits[4:], bits[:4])),
    product_bits,
  )
  inverse_output = _modinv_gf2_4_bits(inverse_input)
  a, b, c, d, e, f, g, h = (*inverse_input, *inverse_output)
  inverse_witness = int(
    (1 - a) & (1 - b) & (1 - g) & (1 - h)
    & (
      (1 - c) & (1 - d) & (1 - e) & (1 - f)
      | c & d & e & (1 - f)
      | (1 - c) & d & (1 - e) & f
    )
  )
  _, second_witnesses = _mul_gf2_4_traced(
    inverse_output, bits[4:]
  )
  _, third_witnesses = _mul_gf2_4_traced(
    inverse_output, bits[:4]
  )
  result = (
    *first_witnesses,
    *second_witnesses,
    *third_witnesses,
    inverse_witness,
  )
  if len(result) != 19:
    raise AssertionError("the recursive inverse must contain 19 witnesses")
  return tuple(map(int, result))


def _permutation(width: int, function: Callable[[Sequence[int]], list[int]]
                 ) -> tuple[int, ...]:
  values = []
  for integer in range(1 << width):
    bits = tuple(
      (integer >> shift) & 1 for shift in reversed(range(width))
    )
    values.append(_bits_to_integer(function(bits)))
  result = tuple(values)
  if sorted(result) != list(range(1 << width)):
    raise AssertionError("the tower-field inverse is not a permutation")
  if any(result[result[value]] != value for value in range(1 << width)):
    raise AssertionError("the tower-field inverse is not involutive")
  return result


def modinv_gf2_4_permutation() -> tuple[int, ...]:
  """Return the 16-entry inverse permutation in the repository tower basis."""

  result = _permutation(4, _modinv_gf2_4_bits)
  expected = (0, 4, 12, 8, 1, 10, 14, 13, 3, 11, 5, 9, 2, 7, 6, 15)
  if result != expected:
    raise AssertionError("GF(2^4) basis convention changed")
  return result


def modinv_gf2_8_permutation() -> tuple[int, ...]:
  """Return the 256-entry inverse permutation used by ``modinv_gf2_8``."""

  return _permutation(8, _modinv_gf2_8_bits)


def modinv_gf2_8_quadratic_trade_monomials(
) -> tuple[tuple[int, int], ...]:
  """Return a degree-two ANF solution of all one-bit trade equations."""

  return _MODINV_GF2_8_QUADRATIC_TRADE_MONOMIALS


def modinv_gf2_8_quadratic_trade_auxiliary(
    semantic: Sequence[int | bool],
) -> int:
  """Evaluate the compact quadratic trade-coloring candidate.

  This function breaks every four-row octahedral trade.  That is necessary
  but not sufficient for an ideal QUBO: higher signed circuits and
  coefficient-cone exposure remain to be checked.
  """

  if len(semantic) != 16:
    raise ValueError("GF(2^8) inversion has sixteen semantic bits")
  bits = tuple(map(int, semantic))
  result = 0
  for first, second in _MODINV_GF2_8_QUADRATIC_TRADE_MONOMIALS:
    result ^= bits[first] & bits[second]
  return result


def make_gf2_inversion_relation(width: int) -> Callable[..., bool]:
  """Return the graph predicate ``output == inverse(input)``.

  The only supported widths are four and eight because those are the two
  tower-field relations implemented by the original CryptoQUBO AES code.
  Input and output bits are both big-endian.
  """

  if width == 4:
    permutation = modinv_gf2_4_permutation()
  elif width == 8:
    permutation = modinv_gf2_8_permutation()
  else:
    raise ValueError("tower-field inversion currently supports widths 4 and 8")

  def relation(*values: int | bool) -> bool:
    if len(values) != 2 * width:
      raise TypeError(f"expected {2 * width} arguments, got {len(values)}")
    return (
      _bits_to_integer(values[width:])
      == permutation[_bits_to_integer(values[:width])]
    )

  return relation


def modinv_gf2_4_auxiliary_bit(
    semantic: Sequence[int | bool],
) -> int:
  """Return the one-bit witness used by the compact inversion certificate."""

  if len(semantic) != 8:
    raise ValueError("GF(2^4) inversion has eight semantic bits")
  a, b, c, d, e, f, g, h = map(int, semantic)
  return int(
    (1 - a)
    and (1 - b)
    and (1 - g)
    and (1 - h)
    and (
      ((1 - c) and (1 - d) and (1 - e) and (1 - f))
      or (c and d and e and (1 - f))
      or ((1 - c) and d and (1 - e) and f)
    )
  )


@dataclass(frozen=True)
class GF2InversionQuboEncoding:
  """An ideal QUBO in constant/linear/lexicographic-pair order."""

  field_bits: int
  auxiliary_count: int
  coefficients: tuple[int, ...]
  auxiliary_truth_columns: tuple[tuple[int, ...], ...]
  status: str = "sat"
  message: str = ""

  @property
  def semantic_count(self) -> int:
    return 2 * self.field_bits

  @property
  def variable_count(self) -> int:
    return self.semantic_count + self.auxiliary_count


def modinv_gf2_4_qubo() -> GF2InversionQuboEncoding:
  """Return the globally auxiliary-minimal direct ``GF(2^4)`` QUBO."""

  column = tuple(
    modinv_gf2_4_auxiliary_bit(bits)
    for bits in product((0, 1), repeat=8)
  )
  return GF2InversionQuboEncoding(
    field_bits=4,
    auxiliary_count=1,
    coefficients=_MODINV_GF2_4_COEFFICIENTS,
    auxiliary_truth_columns=(column,),
    message=(
      "direct one-auxiliary tower-field inverse; globally minimal auxiliary "
      "count; exhaustive lifted-cube certificate; max coefficient 38"
    ),
  )


def verify_gf2_inversion_qubo(
    encoding: GF2InversionQuboEncoding,
) -> tuple[bool, str]:
  """Exhaustively verify nonnegativity and ideal existential zero semantics."""

  if encoding.status != "sat":
    return False, "encoding status is not SAT"
  relation = make_gf2_inversion_relation(encoding.field_bits)
  row_count = 1 << encoding.semantic_count
  if any(len(column) != row_count
         for column in encoding.auxiliary_truth_columns):
    return False, "an auxiliary truth column has the wrong length"
  for semantic in product((0, 1), repeat=encoding.semantic_count):
    row = _bits_to_integer(semantic)
    energies = tuple(
      evaluate_qubo(encoding.coefficients, semantic + auxiliary)
      for auxiliary in product((0, 1), repeat=encoding.auxiliary_count)
    )
    if min(energies) < 0:
      return False, f"negative energy at semantic row {row}"
    if relation(*semantic):
      if min(energies) != 0:
        return False, f"valid semantic row {row} has no zero witness"
      witness = tuple(
        column[row] for column in encoding.auxiliary_truth_columns
      )
      if evaluate_qubo(encoding.coefficients, semantic + witness) != 0:
        return False, f"stored witness is nonzero at semantic row {row}"
    elif min(energies) < 1:
      return False, f"invalid semantic row {row} is not separated"
  return True, "verified"


def modinv_gf2_4_zero_auxiliary_trade_certificate(
) -> tuple[tuple[tuple[int, ...], tuple[int, ...]], ...]:
  """Return the four exact moment trades obstructing zero auxiliaries."""

  relation = make_gf2_inversion_relation(4)
  table = tuple(
    relation(*bits) for bits in product((0, 1), repeat=8)
  )
  certificates = []
  for zero_side in octahedral_trade_hyperedges(table, 8):
    invalid_side = octahedral_invalid_trade_side(
      table, 8, zero_side
    )
    if invalid_side is None:
      raise AssertionError("trade hyperedge has no invalid side")
    certificates.append((zero_side, invalid_side))
  return tuple(certificates)


def verify_modinv_gf2_4_minimality_certificate() -> tuple[bool, str]:
  """Verify the trade lower bound and the one-auxiliary construction."""

  relation = make_gf2_inversion_relation(4)
  table = tuple(
    relation(*bits) for bits in product((0, 1), repeat=8)
  )
  certificates = modinv_gf2_4_zero_auxiliary_trade_certificate()
  if not certificates:
    return False, "no zero-auxiliary obstruction was found"
  for zero_side, invalid_side in certificates:
    zero_moment = tuple(map(sum, zip(*(
      qubo_features(tuple(
        (row >> shift) & 1 for shift in reversed(range(8))
      ))
      for row in zero_side
    ))))
    invalid_moment = tuple(map(sum, zip(*(
      qubo_features(tuple(
        (row >> shift) & 1 for shift in reversed(range(8))
      ))
      for row in invalid_side
    ))))
    if zero_moment != invalid_moment:
      return False, "reported trade does not preserve quadratic moments"
    if not all(table[row] for row in zero_side):
      return False, "a zero-side row is not in the inverse graph"
    if all(table[row] for row in invalid_side):
      return False, "an invalid trade side lies entirely in the graph"
  verified, message = verify_gf2_inversion_qubo(modinv_gf2_4_qubo())
  if not verified:
    return False, message
  return True, "verified globally minimal at one auxiliary"


def modinv_gf2_8_trade_calibration() -> dict[str, int | str]:
  """Return the exact level-one trade status of direct ``GF(2^8)`` inversion.

  Zero auxiliaries are impossible.  At width one the octahedral system is
  consistent, so the trade layer produces a candidate Boolean function but
  does not by itself prove that a one-auxiliary QUBO exists.
  """

  relation = make_gf2_inversion_relation(8)
  table = tuple(
    relation(*bits) for bits in product((0, 1), repeat=16)
  )
  width_zero = find_trade_syndrome_coloring(table, 16, 0)
  width_one = find_trade_syndrome_coloring(table, 16, 1)
  return {
    "hyperedges": len(width_zero.hyperedges),
    "width_zero": width_zero.status,
    "width_one": width_one.status,
    "width_one_sat_variables": width_one.sat_variables,
    "width_one_sat_clauses": width_one.sat_clauses,
  }

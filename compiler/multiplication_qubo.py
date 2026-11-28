"""Solver-free QUBO constructions for fixed-width integer multiplication.

The module contains a width-independent transition tile for unsigned 2-by-k
multiplication.  Summing that tile over the multiplier columns gives an ideal
QUBO with exactly ``2*k - 3`` auxiliary variables.  Learned exact codebooks
improve the small widths to two, three, and five auxiliaries at k=3,4,5.
All checked-in constructors are solver-free at use time.

The proof is finite: four multiplicand-specific carry potentials make every
reduced transition nonnegative, the potentials telescope between columns, and
a four-state reachability check excludes every invalid zero-cost path whose
final potential is zero.
"""

from __future__ import annotations

from dataclasses import dataclass
import itertools
from typing import Callable, Sequence


__all__ = [
  "MultiplicationQuboEncoding",
  "evaluate_qubo_encoding",
  "make_rectangular_multiplication_relation",
  "schoolbook_multiplication_qubo",
  "serial_multiplication_carry_values",
  "serial_multiplication_carry_widths",
  "three_by_three_four_aux_masks",
  "three_by_three_four_aux_qubo",
  "three_by_three_five_aux_masks",
  "three_by_three_five_aux_qubo",
  "three_by_three_sparse_patch_masks",
  "three_by_three_sparse_patch_qubo",
  "three_by_four_composed_masks",
  "three_by_four_composed_qubo",
  "three_by_four_eight_aux_masks",
  "three_by_four_eight_aux_qubo",
  "three_by_four_seven_aux_masks",
  "three_by_four_seven_aux_qubo",
  "two_by_four_three_aux_masks",
  "two_by_four_three_aux_qubo",
  "two_by_four_four_aux_masks",
  "two_by_four_four_aux_qubo",
  "two_by_three_two_aux_masks",
  "two_by_three_two_aux_qubo",
  "two_by_five_five_aux_masks",
  "two_by_five_five_aux_qubo",
  "two_by_k_carry_qubo",
  "two_by_k_direct_qubo_coefficients",
  "two_by_k_multiplication_carry_masks",
  "verify_two_by_k_tile_certificate",
]


# Exact constant/linear/lexicographic-pair coefficients on the twelve
# semantic bits followed by three learned witnesses.  A SAT/Farkas CEGAR
# search changed only four valid-row labels from a quotient of the older
# four-coordinate certificate.  Exact exhaustive verification covers all
# 2**15 lifted rows.
_TWO_BY_FOUR_THREE_AUX_ATOM_COEFFICIENTS = (
  0, 0, 0, 0, 0, 0, 0, 165, 37, 55, 81, 97, 83, 60, 185, 60, 61, 5, 25,
  55, 5, 6, -20, 10, -20, -70, -31, -40, -131, -40, 25, 15, 35, 47, -51,
  -1, -30, -60, -82, -78, 25, -115, 49, 0, 0, 0, -107, -22, -50, -20, 0,
  20, 30, 25, 52, 0, 0, 0, -10, 10, -36, -10, 6, 36, -30, -40, 0, 10, 0,
  10, -10, -50, -20, -60, -85, 0, 6, 1, 0, -10, -32, -52, 16, -16, 15,
  27, 110, 25, -16, -47, -53, -62, -118, 7, 5, -1, -6, -15, -11, 1, 10,
  -10, -20, -25, -30, -80, 20, 4, -66, 35, -15, 52, 24, 106, 5, 26, 62,
  6, 60, 20, 31,
)

_TWO_BY_FOUR_THREE_AUX_LABELS = (
  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  0, 0, 4, 4, 1, 1, 5, 5, 0, 0, 4, 4, 1, 1, 5, 5,
  2, 0, 4, 2, 3, 1, 2, 2, 2, 0, 4, 2, 3, 1, 3, 3,
)

_TWO_BY_THREE_TWO_AUX_ATOM_COEFFICIENTS = (
  0, 0, 0, 0, 0, 0, 63, 45, 29, 37, 38, 35, 23, 0, 22, 8, 14, -34,
  -27, -7, -2, -13, -9, -20, 1, 14, 16, -15, -14, -15, -34, -17, 17,
  34, 0, 0, -36, -16, -15, 9, 4, -24, 8, 0, -22, -25, -13, -17, 2, 42,
  4, -4, -3, 10, -14, -37, -10, -11, 38, 21, 6, 0, -3, -6, 15, 19, -1,
  -26, -7, 4, -14, -11, -24, 12, -32, -21, 14, 15, 10,
)

_TWO_BY_THREE_TWO_AUX_LABELS = (
  0, 0, 0, 0, 0, 0, 0, 0,
  0, 0, 0, 0, 0, 0, 0, 0,
  0, 3, 1, 1, 2, 3, 1, 3,
  0, 0, 1, 0, 2, 2, 0, 0,
)

_TWO_BY_FIVE_FIVE_AUX_ATOM_COEFFICIENTS = (
  0, 0, 0, 0, 0, 0, 0, 0, 1008, 726, 226, 147, 1060, 2048, 1476, 1441,
  2602, 2148, 477, 4067, 0, 152, 347, 1383, 50, 85, -342, -400, -148, -4,
  0, 541, 0, -628, -1935, -2054, -420, -1671, 2, 24, 142, 431, 1472, -60,
  0, -4, -141, -1058, -1998, -1474, 528, 1626, 998, -18, -1814, 0, 0, 0,
  0, -696, -478, -224, 4, 72, 0, 0, 0, 72, 94, 160, 392, 0, 0, 0, -124,
  -140, 4, -30, -22, 0, 0, 27, -1, -152, -402, -228, 0, 0, -70, -58, 0,
  -45, -144, -95, 0, 114, -1179, -1467, 71, -1524, 0, -42, -48, 48, -70,
  -359, -481, 0, 481, -643, 972, 0, -996, -8, 0, 0, 0, 0, -1470, -1474,
  -848, 867, 761, -75, -85, 676, 288, -12, -74, 2, 0, 6, -78, -18, -106,
  -402, 148, 4, 0, 48, 0, -48, -96, -44, 56, -232, -8, -72, -48, 0, 48,
  24, 8, -84, -160, 67, 70, 0, -70, -67, -108, 34, 132, 454, 0, -454,
  -775, -924, 94, 896, 1470, -1169, -1563, -972, 48, 1093, 0, 0, 0, 0, 0,
  696, 192, 0, -1035, 1345, -71, -22, 77, 141, 348,
)

_TWO_BY_FIVE_FIVE_AUX_LABELS = (
  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  0, 16, 8, 24, 4, 20, 12, 28, 2, 18, 10, 26, 6, 22, 14, 30,
  0, 16, 8, 24, 4, 20, 12, 28, 2, 18, 10, 26, 6, 22, 14, 30,
  0, 16, 8, 17, 4, 20, 9, 17, 2, 18, 10, 19, 5, 21, 9, 17,
  0, 16, 8, 17, 4, 20, 9, 17, 2, 18, 10, 3, 5, 21, 9, 17,
)


# Exact constant/linear/lexicographic-pair coefficients on the twelve
# semantic bits followed by four learned witnesses.  This improves the
# width-independent 2-by-k construction specifically at k=4 from five
# auxiliaries to four; exhaustive verification covers all 2**16 lifted rows.
_TWO_BY_FOUR_FOUR_AUX_ATOM_COEFFICIENTS = (
  0, 0, 0, 0, 0, 0, 0, 28, 14, 10, 23, 10, 21, 24, 9, 28, 20, 0, 6, 14,
  2, 2, -6, -12, -4, -5, 3, 0, -15, -2, -12, -16, 2, 3, 2, 10, -8, 0,
  -4, -10, -8, -12, 0, 10, -8, 9, 0, 0, 0, -20, -8, -8, 0, 0, 0, 0, 0,
  8, 4, 0, 0, 2, -4, 0, -16, -1, 8, -7, 16, -15, -16, 0, -2, 0, 0, 0,
  -4, 0, 4, -4, -8, 0, 0, 0, 0, -5, -3, -19, -9, 5, 2, 8, 11, 16, 0,
  5, 0, -5, 2, -10, -14, 4, 0, 0, 0, 0, 0, -2, 4, 0, 0, 0, 0, 0, -4,
  -8, 1, -3, 7, -23, 8, 0, 3, -12, -4, 8, -3, 5, 3, -6, -8, -4, -4, 3,
  0, 0, 11,
)

_TWO_BY_FOUR_FOUR_AUX_LABELS = (
  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  0, 8, 4, 12, 1, 9, 5, 13, 0, 8, 4, 12, 1, 9, 5, 13,
  0, 8, 4, 2, 1, 9, 10, 2, 0, 8, 4, 10, 1, 9, 11, 3,
)


def serial_multiplication_carry_widths(
  first_bits: int,
  second_bits: int,
) -> tuple[int, ...]:
  """Return exact binary widths of carries internal to a serial multiplier.

  The complete ``first_bits``-bit left operand is multiplied by one bit of
  the right operand per transition.  The final carry aliases the high
  ``first_bits`` product bits, so only the first ``second_bits-1`` widths are
  returned.
  """

  if first_bits < 1 or second_bits < 2:
    raise ValueError("serial multiplication needs widths >= 1 and >= 2")
  maximum_left = (1 << first_bits) - 1
  maximum_carry = 0
  widths = []
  for column in range(second_bits - 1):
    maximum_carry = (maximum_left + maximum_carry) >> 1
    widths.append(maximum_carry.bit_length())
  return tuple(widths)


def serial_multiplication_carry_values(
  first_bits: int,
  second_bits: int,
  left: int,
  right: int,
) -> tuple[int, ...]:
  """Return little-endian bits of every internal serial carry state."""

  if not 0 <= left < 1 << first_bits:
    raise ValueError("left operand is outside its declared width")
  if not 0 <= right < 1 << second_bits:
    raise ValueError("right operand is outside its declared width")
  widths = serial_multiplication_carry_widths(first_bits, second_bits)
  carry = 0
  result = []
  for column, width in enumerate(widths):
    carry = (left * ((right >> column) & 1) + carry) >> 1
    result.extend((carry >> bit) & 1 for bit in range(width))
  return tuple(result)


# Exact constant/linear/lexicographic-pair coefficients on the 12 semantic
# bits followed by six witnesses.  This certificate was reconstructed from
# the sparse-patch witness and exhaustively checked on all 2**18 rows.
_THREE_BY_THREE_ATOM_COEFFICIENTS = (
  0, 0, 0, 0, 0, 0, 0, 445, 122, 33, 24, 16, 15, 80, 32, 16, 49, 9,
  12, 0, 0, 1, 5, 1, -8, -3, -3, -4, 0, 0, 0, -3, -6, 3, 4, 3, 0, 3,
  9, 3, -81, -44, -13, -14, -8, 6, 42, 17, 12, -9, 30, -7, 1, 1, 9,
  -10, -7, -6, 0, -7, -13, 7, 6, 0, 6, -5, 0, 0, 0, -13, -15, 3, -2,
  0, 0, -7, 11, 8, -18, -4, 11, 0, -122, -59, -23, -19, -10, 0, 61,
  0, 34, 23, 19, 12, -11, -3, -6, -2, -5, -11, 8, 6, -10, 7, 2, -7,
  376, 184, 146, 58, -8, -363, -167, -108, -148, -122, -69, 88, 68,
  28, -1, -178, -75, -57, -56, -59, -32, 34, 14, 2, -92, -41, -19,
  -48, -25, -12, 8, 0, -66, -34, -19, -32, -23, -8, 5, -28, -14, -8,
  -14, -8, -4, 6, -2, 0, -2, 0, -4, 63, 44, 62, 57, 30, 4, 34, 25,
  20, 19, 14, 7, 7, 0, 8,
)

# Exact constant/linear/lexicographic-pair coefficients on the 12 semantic
# bits followed by five learned witnesses.  The latent codebook was found by
# alternating LP label inference, exactified by the fixed-witness oracle, and
# exhaustively checked on all 2**17 lifted rows.
_THREE_BY_THREE_FIVE_AUX_ATOM_COEFFICIENTS = (
  0, 43, 21, 0, 0, 0, 52, 312, 58, 89, 34, 77,
  121, 35, 11, 50, 19, 39, 21, -43, 30, 6, 21, 0,
  -30, 6, 0, 16, 3, -64, -28, -8, -21, -49, -15, 22,
  12, 26, -23, -40, 18, -25, 18, -1, 31, -9, -46, -32,
  -60, 3, 18, 29, -109, -8, -71, -13, -70, -105, 38, 64,
  75, 7, 80, 0, 0, -69, -40, -2, -24, 0, 6, 0,
  24, -7, 0, -21, 19, -28, -17, -29, -5, -9, -20, 10,
  -11, 18, -19, 9, 55, -17, -30, -2, -16, -97, -36, -36,
  16, -71, -23, 72, 81, 58, 27, 22, -75, -132, -105, -61,
  -53, 12, 29, -3, 1, -20, -10, 9, 21, 28, 1, 22,
  78, 25, -20, -118, 27, -77, -4, -4, -28, -28, 8, 9,
  20, 40, -9, -13, -34, -23, -57, 40, -22, -88, 48, -27,
  26, -56, 29, 9, 40, 36, 11, -1, 92, 30,
)

# Five-bit labels in lexicographic (left, right) operand order.  Keeping the
# 64 small labels is substantially more readable than five 4096-bit masks;
# :func:`three_by_three_five_aux_masks` expands them only when requested.
_THREE_BY_THREE_FIVE_AUX_LABELS = (
  0, 2, 2, 10, 0, 2, 2, 2,
  0, 0, 2, 2, 0, 0, 2, 2,
  1, 3, 8, 11, 5, 7, 9, 11,
  2, 6, 2, 6, 4, 5, 2, 2,
  20, 24, 9, 25, 20, 24, 20, 25,
  0, 8, 1, 9, 16, 20, 20, 30,
  9, 27, 9, 11, 21, 29, 30, 31,
  2, 9, 9, 10, 20, 31, 31, 30,
)

# Exact constant/linear/lexicographic-pair coefficients on the 12 semantic
# bits followed by four learned witnesses.  This certificate was found by
# dropping one coordinate from the structural five-bit codebook, alternating
# LP exposure with minimum-energy relabeling, and exactifying the resulting
# codebook.  Exhaustive verification covers all 2**16 lifted rows.
_THREE_BY_THREE_FOUR_AUX_ATOM_COEFFICIENTS = (
  0, 0, 0, 0, 0, 62, 0, 268, 103, 71, 111, 111, 123, 141, 70, 73, 30,
  0, 0, 44, 1, 28, -167, -90, -57, -31, -13, 27, -25, 72, 33, 39, 0,
  28, -35, 64, -1, -12, 15, -20, -58, -27, 3, -70, 15, 79, 15, 4, 25,
  13, 11, -11, -3, -24, -61, 9, 11, -33, 8, 0, 0, -60, -57, -16, -14,
  0, 11, -13, -13, -14, 0, -62, -82, -28, -30, -80, 24, -17, 108, 52,
  -27, -92, 0, 0, 3, 28, -97, -62, -74, -29, 70, 121, 159, 89, 161,
  22, -15, -104, -155, -36, -11, 44, 68, 2, -12, -41, -47, -15, 0,
  44, -3, 25, -60, -85, 41, -24, 10, 43, -178, -90, 45, 0, 51, 0, 9,
  -26, -96, -101, -36, 50, -48, 124, -139, 2, -57, 11, -14,
)

# Four-bit labels in lexicographic (left, right) operand order.  These are the
# only truth-table values needed by the checked-in solver-free construction;
# invalid semantic rows may use any auxiliary label because the QUBO assigns
# their entire fiber positive energy.
_THREE_BY_THREE_FOUR_AUX_LABELS = (
  0, 0, 1, 0, 0, 0, 1, 0,
  0, 8, 3, 1, 10, 8, 11, 11,
  4, 4, 4, 4, 4, 4, 4, 4,
  0, 4, 7, 4, 14, 12, 7, 14,
  0, 8, 1, 8, 10, 8, 1, 8,
  0, 8, 1, 9, 10, 8, 11, 11,
  0, 8, 4, 0, 4, 12, 14, 4,
  0, 8, 11, 8, 14, 14, 7, 14,
)

# Exact atom-order coefficients and valid-row labels for the nonlinear
# eight-coordinate quotient of :func:`three_by_four_composed_qubo`.
_THREE_BY_FOUR_EIGHT_AUX_ATOM_COEFFICIENTS = (
  0, 0, 0, 0, 0, 0, 1730, 0, 7313, 1792, 1583, 1943, 5352, 3651,
  13130, 10417, 3473, 3187, 4780, 2319, 6831, 2896, 4780, 0, 0, 874,
  1219, -198, 581, -3746, -1227, -763, -832, -20, -150, 1285, -4291,
  -2463, -821, -1856, 1653, 2776, 423, 776, 0, 459, 560, -1318, 1780,
  -456, 0, -529, -335, -2343, -1999, -1386, -148, 460, 335, 2552,
  -2319, -371, 4493, -1508, 160, 673, 2189, 847, 478, -150, 0, -230,
  -1872, -878, -5619, -444, 0, -2151, 3946, 2262, -4619, 202, -555, 0,
  0, 0, -1817, -1439, -1268, -1873, 261, -11, 571, 833, 1236, 1126,
  -250, 418, 290, 0, -1416, 0, 0, 0, -30, 0, 0, -89, -31, -110, -1706,
  -1298, -606, -484, -83, -632, 0, -394, -1730, 590, 20, -224, 36,
  -3193, 1111, -3368, -3410, 304, -2050, 5295, 2455, -2552, -4626,
  -837, -2448, -40, 215, -60, 490, -3215, -6245, 315, -648, -147,
  -1081, -323, 3079, 4217, 2654, 2254, 580, 1354, 61, 405, 1797,
  -3427, -356, 1119, -238, -540, -447, -1113, -4839, 518, 1283, 0,
  11, -290, -761, -456, -556, 29, -502, -330, 0, -163, 1102, -37,
  -204, -281, 343, -1751, -355, 26, -663, -235, -81, 2384, -261, 46,
  -511, -552, -1102, -1086, 250, -532, -290, -71, 1376, 129, 4286,
  4055, 186, 2364, -8246, -2683, 4465, -1332, 331, 2264, -127, 304,
  192, -405, 106, -124, -3982, -631, 1372, -222, 4955, -9758,
  -4375, 5387, -2574, -2732, 3235, 2182, -2514, -4356, -3304, 578,
  3938, 881, 831, 206, -1671, 81, -2695, -4427, -3383, 4557, -531,
  -2090, 4874, -10105, 1749, -134, -4103, 498, -477, -1829, -193, 176,
)

_THREE_BY_FOUR_EIGHT_AUX_LABELS = (
  0, 0, 2, 0, 0, 0, 2, 0, 0, 0, 2, 0, 0, 0, 2, 0,
  0, 16, 6, 2, 20, 16, 22, 22, 0, 16, 6, 2, 20, 16, 22, 22,
  8, 8, 8, 8, 40, 40, 40, 40, 8, 8, 8, 8, 40, 40, 40, 40,
  0, 8, 43, 40, 60, 56, 142, 92, 12, 8, 14, 41, 61, 57, 111, 93,
  0, 16, 34, 48, 64, 80, 98, 112, 0, 16, 34, 48, 84, 80, 98, 112,
  0, 16, 34, 50, 84, 112, 118, 150, 32, 16, 34, 18, 84, 81, 87, 150,
  0, 16, 40, 64, 104, 120, 156, 168, 0, 16, 40, 65, 105, 121, 156, 168,
  0, 16, 34, 16, 124, 156, 174, 220, 40, 56, 3, 81, 85, 156, 143, 221,
)

_THREE_BY_FOUR_SEVEN_AUX_ATOM_COEFFICIENTS = (
  0, 0, 370, 0, 0, 0, 29470, 0, 318412, 139362, 55415, 81512, 17786,
  74351, 76834, 132760, 78800, 72721, 67998, 105774, 46547, 64488, -370,
  0, 25991, 79917, 3809, 7622, -124817, -79142, -31523, 52782, -3291,
  1776, 18045, -53621, -54427, -70723, -32405, 17980, 370, 54977, 0,
  60947, 56295, -12977, 21672, -99740, -49405, -11690, -54452, -11609,
  -21820, -14171, 44590, 1561, 54526, 8501, -106144, 39541, 33470, 8725,
  2516, 5254, 27889, 14090, -6505, -2072, -22815, -2738, -25077, -49199,
  19823, 2072, 20447, 74, 0, -2738, -22815, 9231, 0, 0, -156421,
  -86211, -45351, -67422, -4988, 2738, 174, 73207, 84893, 57360, 6987,
  -48426, 0, -18165, 20302, 3108, -51420, -51328, -11394, -2884,
  -17564, 222, 10164, -61695, -78800, -12523, -8253, -47104, -11971,
  26986, -29470, -7684, 2368, -6325, 1507, -23040, 31912, 3996, -55696,
  -13977, -7832, 22744, -10020, -76017, -2450, 20959, -3552, 5772, -174,
  14264, -74203, -55524, 26696, -3108, -3748, -27806, 10869, 82814,
  -10229, 157403, 73563, -25222, 10896, -24337, -10375, -111884,
  -62811, 38472, -9231, 95990, 27176, -141773, 21607, 7198, -2368, 3700,
  -2246, -55330, -19052, 496, 3921, 45799, 0, -44418, 7294, 11313,
  -8510, 2072, 19216, -37988, 4931, -15013, -10895, -222, 18255, -1359,
  -2072, 0, -54903, -59438, -133776, -640, 49230, -2173, 87430, -16706,
  8240, 73716, 20737, 4946, -44168, 10390, 31193, 8696, 39248, -29656,
  6142, 2664, 18038, -10869, -83702, 10055, -18546, -8806, 1776, -23621,
  0, -22385, 5513, 105529, 80627, -53413, -95777, 23752, 72414, 62620,
  3008, 5948, 12193, -51483, 1271, -63545, 1803, -75750, -9132, -34301,
  -17984, 36186, -71047, -26018,
)

_THREE_BY_FOUR_SEVEN_AUX_LABELS = (
  0, 0, 2, 0, 0, 32, 23, 53, 0, 0, 2, 21, 21, 21, 23, 21,
  0, 0, 2, 2, 0, 8, 2, 31, 0, 0, 2, 2, 0, 29, 2, 31,
  4, 4, 0, 0, 20, 20, 20, 20, 4, 4, 4, 4, 20, 20, 20, 20,
  4, 4, 2, 20, 20, 28, 39, 45, 4, 4, 2, 5, 5, 13, 70, 29,
  0, 8, 18, 24, 32, 40, 50, 56, 0, 8, 18, 24, 32, 40, 50, 56,
  0, 8, 18, 26, 40, 56, 58, 74, 16, 24, 2, 10, 40, 41, 43, 59,
  0, 8, 16, 76, 52, 60, 76, 92, 0, 8, 20, 77, 53, 61, 45, 108,
  0, 8, 18, 40, 60, 76, 94, 108, 20, 8, 11, 41, 45, 61, 79, 109,
)


@dataclass(frozen=True)
class MultiplicationQuboEncoding:
  """A constructive ideal-QUBO result in CryptoQUBO coefficient order."""

  n: int
  nsubs: int
  coefficients: tuple[int, ...]
  substitutions: tuple[int, ...]
  status: str = "sat"
  coefficients_integral: bool = True
  message: str = ""


def make_rectangular_multiplication_relation(
    first_bits: int, second_bits: int
) -> Callable[..., bool]:
  """Return the big-endian graph relation for unsigned multiplication."""
  if first_bits <= 0 or second_bits <= 0:
    raise ValueError("factor widths must be positive")
  product_bits = first_bits + second_bits

  def relation(*values: int | bool) -> bool:
    expected = 2 * product_bits
    if len(values) != expected:
      raise TypeError(f"expected {expected} arguments, got {len(values)}")
    first = sum(
      int(bit) << shift
      for bit, shift in zip(
        values[:first_bits], reversed(range(first_bits))
      )
    )
    second = sum(
      int(bit) << shift
      for bit, shift in zip(
        values[first_bits:product_bits], reversed(range(second_bits))
      )
    )
    product = sum(
      int(bit) << shift
      for bit, shift in zip(
        values[product_bits:], reversed(range(product_bits))
      )
    )
    return first * second == product

  return relation


def evaluate_qubo_encoding(
    coefficients: Sequence[int | float],
    original: Sequence[int | bool],
    auxiliary: Sequence[int | bool],
) -> float:
  """Evaluate the coefficient layout used by :mod:`qubo_encoding`.

  Terms are ordered as original linear, original pairs, original/auxiliary
  pairs grouped by auxiliary, auxiliary linear, auxiliary pairs, constant.
  """
  n, nsubs = len(original), len(auxiliary)
  expected = (n + nsubs) * (n + nsubs + 1) // 2 + 1
  if len(coefficients) != expected:
    raise ValueError(f"expected {expected} coefficients")
  position = 0
  energy = 0.0
  for value in original:
    energy += float(coefficients[position]) * int(value)
    position += 1
  for first in range(n):
    for second in range(first + 1, n):
      energy += (
        float(coefficients[position])
        * int(original[first])
        * int(original[second])
      )
      position += 1
  for auxiliary_value in auxiliary:
    for original_value in original:
      energy += (
        float(coefficients[position])
        * int(original_value)
        * int(auxiliary_value)
      )
      position += 1
  for value in auxiliary:
    energy += float(coefficients[position]) * int(value)
    position += 1
  for first in range(nsubs):
    for second in range(first + 1, nsubs):
      energy += (
        float(coefficients[position])
        * int(auxiliary[first])
        * int(auxiliary[second])
      )
      position += 1
  energy += float(coefficients[position])
  return energy


def _atom_coefficients_to_legacy(
    coefficients: Sequence[int], n: int, nsubs: int
) -> tuple[int, ...]:
  """Convert constant/linear/all-pairs order to CryptoQUBO legacy order."""

  total = n + nsubs
  expected = 1 + total + total * (total - 1) // 2
  if len(coefficients) != expected:
    raise ValueError("atom coefficient vector has the wrong dimension")
  linear = tuple(int(value) for value in coefficients[1:1 + total])
  pairs = {}
  position = 1 + total
  for first in range(total):
    for second in range(first + 1, total):
      pairs[first, second] = int(coefficients[position])
      position += 1
  return (
    *linear[:n],
    *(pairs[first, second]
      for first in range(n) for second in range(first + 1, n)),
    *(pairs[original, n + auxiliary]
      for auxiliary in range(nsubs) for original in range(n)),
    *linear[n:],
    *(pairs[n + first, n + second]
      for first in range(nsubs) for second in range(first + 1, nsubs)),
    int(coefficients[0]),
  )


def three_by_three_sparse_patch_masks() -> tuple[int, ...]:
  """Return the six witnesses of the exact sparse-patch 3-by-3 QUBO.

  Five columns are ordinary partial products ``p00,p01,p02,p10,p20``.
  The sixth starts as ``p12`` and is complemented only for operand pairs
  ``(3,6)`` and ``(6,3)``.  Bits inside each factor are big-endian.
  """

  relation = make_rectangular_multiplication_relation(3, 3)
  masks = [0] * 6
  products = ((0, 0), (0, 1), (0, 2), (1, 0), (2, 0))
  for first in range(8):
    first_bits = tuple((first >> shift) & 1 for shift in (2, 1, 0))
    for second in range(8):
      second_bits = tuple((second >> shift) & 1 for shift in (2, 1, 0))
      product = first * second
      output_bits = tuple((product >> shift) & 1 for shift in (5, 4, 3, 2, 1, 0))
      semantic = first_bits + second_bits + output_bits
      if not relation(*semantic):
        raise AssertionError("constructed multiplication row is invalid")
      row = int("".join(map(str, semantic)), 2)
      values = [
        first_bits[i] & second_bits[j] for i, j in products
      ]
      values.append(
        (first_bits[1] & second_bits[2])
        ^ int((first, second) in ((3, 6), (6, 3)))
      )
      for index, value in enumerate(values):
        masks[index] |= int(value) << row
  return tuple(masks)


def two_by_four_four_aux_masks() -> tuple[int, ...]:
  """Return the four learned witnesses of the exact 2-by-4 QUBO."""

  masks = [0] * 4
  for first in range(4):
    for second in range(16):
      row = int(f"{first:02b}{second:04b}{first * second:06b}", 2)
      label = _TWO_BY_FOUR_FOUR_AUX_LABELS[16 * first + second]
      for coordinate in range(4):
        masks[coordinate] |= (
          (label >> (3 - coordinate)) & 1
        ) << row
  return tuple(masks)


def two_by_four_three_aux_masks() -> tuple[int, ...]:
  """Return the three learned witnesses of the minimum-frontier 2-by-4 QUBO."""

  masks = [0] * 3
  for first in range(4):
    for second in range(16):
      row = int(f"{first:02b}{second:04b}{first * second:06b}", 2)
      label = _TWO_BY_FOUR_THREE_AUX_LABELS[16 * first + second]
      for coordinate in range(3):
        masks[coordinate] |= (
          (label >> (2 - coordinate)) & 1
        ) << row
  return tuple(masks)


def two_by_four_three_aux_qubo() -> MultiplicationQuboEncoding:
  """Return the exact three-auxiliary QUBO for 2-by-4 multiplication."""

  return MultiplicationQuboEncoding(
    n=12,
    nsubs=3,
    coefficients=_atom_coefficients_to_legacy(
      _TWO_BY_FOUR_THREE_AUX_ATOM_COEFFICIENTS, 12, 3
    ),
    substitutions=two_by_four_three_aux_masks(),
    message=(
      "exact SAT/Farkas-codebook 2-by-4 construction; exhaustive 2**15-row "
      "certificate; auxiliaries=3; maximum coefficient=185"
    ),
  )


def two_by_three_two_aux_masks() -> tuple[int, ...]:
  """Return the two learned witnesses of the exact 2-by-3 QUBO."""

  masks = [0] * 2
  for first in range(4):
    for second in range(8):
      row = int(f"{first:02b}{second:03b}{first * second:05b}", 2)
      label = _TWO_BY_THREE_TWO_AUX_LABELS[8 * first + second]
      for coordinate in range(2):
        masks[coordinate] |= (
          (label >> (1 - coordinate)) & 1
        ) << row
  return tuple(masks)


def two_by_three_two_aux_qubo() -> MultiplicationQuboEncoding:
  """Return the exact two-auxiliary QUBO for 2-by-3 multiplication."""

  return MultiplicationQuboEncoding(
    n=10,
    nsubs=2,
    coefficients=_atom_coefficients_to_legacy(
      _TWO_BY_THREE_TWO_AUX_ATOM_COEFFICIENTS, 10, 2
    ),
    substitutions=two_by_three_two_aux_masks(),
    message=(
      "exact SAT/Farkas-codebook 2-by-3 construction; exhaustive 2**12-row "
      "certificate; auxiliaries=2; maximum coefficient=63"
    ),
  )


def two_by_five_five_aux_masks() -> tuple[int, ...]:
  """Return the five learned witnesses of the exact 2-by-5 QUBO."""

  masks = [0] * 5
  for first in range(4):
    for second in range(32):
      row = int(f"{first:02b}{second:05b}{first * second:07b}", 2)
      label = _TWO_BY_FIVE_FIVE_AUX_LABELS[32 * first + second]
      for coordinate in range(5):
        masks[coordinate] |= (
          (label >> (4 - coordinate)) & 1
        ) << row
  return tuple(masks)


def two_by_five_five_aux_qubo() -> MultiplicationQuboEncoding:
  """Return the exact five-auxiliary QUBO for 2-by-5 multiplication."""

  return MultiplicationQuboEncoding(
    n=14,
    nsubs=5,
    coefficients=_atom_coefficients_to_legacy(
      _TWO_BY_FIVE_FIVE_AUX_ATOM_COEFFICIENTS, 14, 5
    ),
    substitutions=two_by_five_five_aux_masks(),
    message=(
      "exact SAT/Farkas-codebook 2-by-5 construction; exhaustive 2**19-row "
      "certificate; auxiliaries=5; maximum coefficient=4067"
    ),
  )


def two_by_four_four_aux_qubo() -> MultiplicationQuboEncoding:
  """Return the exact four-auxiliary QUBO for 2-by-4 multiplication."""

  return MultiplicationQuboEncoding(
    n=12,
    nsubs=4,
    coefficients=_atom_coefficients_to_legacy(
      _TWO_BY_FOUR_FOUR_AUX_ATOM_COEFFICIENTS, 12, 4
    ),
    substitutions=two_by_four_four_aux_masks(),
    message=(
      "exact learned-codebook 2-by-4 construction; exhaustive 2**16-row "
      "certificate; auxiliaries=4; maximum coefficient=28"
    ),
  )


def three_by_three_five_aux_masks() -> tuple[int, ...]:
  """Return the five learned witnesses of the exact 3-by-3 QUBO."""

  masks = [0] * 5
  for first in range(8):
    for second in range(8):
      row = int(f"{first:03b}{second:03b}{first * second:06b}", 2)
      label = _THREE_BY_THREE_FIVE_AUX_LABELS[8 * first + second]
      for coordinate in range(5):
        masks[coordinate] |= (
          (label >> (4 - coordinate)) & 1
        ) << row
  return tuple(masks)


def three_by_three_four_aux_masks() -> tuple[int, ...]:
  """Return the four learned witnesses of the exact 3-by-3 QUBO."""

  masks = [0] * 4
  for first in range(8):
    for second in range(8):
      row = int(f"{first:03b}{second:03b}{first * second:06b}", 2)
      label = _THREE_BY_THREE_FOUR_AUX_LABELS[8 * first + second]
      for coordinate in range(4):
        masks[coordinate] |= (
          (label >> (3 - coordinate)) & 1
        ) << row
  return tuple(masks)


def three_by_three_four_aux_qubo() -> MultiplicationQuboEncoding:
  """Return the exact four-auxiliary QUBO for 3-by-3 multiplication."""

  return MultiplicationQuboEncoding(
    n=12,
    nsubs=4,
    coefficients=_atom_coefficients_to_legacy(
      _THREE_BY_THREE_FOUR_AUX_ATOM_COEFFICIENTS, 12, 4
    ),
    substitutions=three_by_three_four_aux_masks(),
    message=(
      "exact learned-codebook 3-by-3 construction; exhaustive 2**16-row "
      "certificate; auxiliaries=4; maximum coefficient=268; "
      "sparse shear at 7*2"
    ),
  )


def three_by_three_five_aux_qubo() -> MultiplicationQuboEncoding:
  """Return the exact five-auxiliary QUBO for 3-by-3 multiplication."""

  return MultiplicationQuboEncoding(
    n=12,
    nsubs=5,
    coefficients=_atom_coefficients_to_legacy(
      _THREE_BY_THREE_FIVE_AUX_ATOM_COEFFICIENTS, 12, 5
    ),
    substitutions=three_by_three_five_aux_masks(),
    message=(
      "exact learned-codebook 3-by-3 construction; exhaustive 2**17-row "
      "certificate; auxiliaries=5; maximum coefficient=312"
    ),
  )


def three_by_three_sparse_patch_qubo() -> MultiplicationQuboEncoding:
  """Return the exact six-auxiliary QUBO for 3-by-3 multiplication.

  This is a fixed, solver-free certificate.  Its sparse-patch witness family
  was rediscovered automatically by SAT/Farkas refinement, while the returned
  coefficients are the smaller of the two independently verified exposures.
  """

  return MultiplicationQuboEncoding(
    n=12,
    nsubs=6,
    coefficients=_atom_coefficients_to_legacy(
      _THREE_BY_THREE_ATOM_COEFFICIENTS, 12, 6
    ),
    substitutions=three_by_three_sparse_patch_masks(),
    message=(
      "exact sparse-patch 3-by-3 construction; exhaustive 2**18-row "
      "certificate; auxiliaries=6"
    ),
  )


def _add_unit_product_balance_atom(
    linear: list[int],
    pairs: dict[tuple[int, int], int],
    weights: dict[int, int],
    product_inputs: tuple[int, int],
) -> None:
  """Accumulate ``2*L**2 + (2c+2d-1)*L + c*d`` by variable index."""

  c, d = product_inputs
  if c == d or c in weights or d in weights:
    raise ValueError("product inputs must be distinct from the linear form")
  items = tuple((index, weight) for index, weight in weights.items() if weight)
  for index, weight in items:
    linear[index] += 2 * weight * weight - weight
  for position, (first, first_weight) in enumerate(items):
    for second, second_weight in items[position + 1:]:
      pair = tuple(sorted((first, second)))
      pairs[pair] = pairs.get(pair, 0) + 4 * first_weight * second_weight
  for index, weight in items:
    for product_input in (c, d):
      pair = tuple(sorted((index, product_input)))
      pairs[pair] = pairs.get(pair, 0) + 2 * weight
  pair = tuple(sorted((c, d)))
  pairs[pair] = pairs.get(pair, 0) + 1


def three_by_four_eight_aux_masks() -> tuple[int, ...]:
  """Return the learned witnesses of the exact eight-auxiliary 3x4 QUBO."""

  masks = [0] * 8
  for first in range(8):
    for second in range(16):
      row = int(f"{first:03b}{second:04b}{first * second:07b}", 2)
      label = _THREE_BY_FOUR_EIGHT_AUX_LABELS[16 * first + second]
      for coordinate in range(8):
        masks[coordinate] |= (
          (label >> (7 - coordinate)) & 1
        ) << row
  return tuple(masks)


def three_by_four_eight_aux_qubo() -> MultiplicationQuboEncoding:
  """Return the exact learned eight-auxiliary 3-by-4 QUBO."""

  return MultiplicationQuboEncoding(
    n=14,
    nsubs=8,
    coefficients=_atom_coefficients_to_legacy(
      _THREE_BY_FOUR_EIGHT_AUX_ATOM_COEFFICIENTS, 14, 8
    ),
    substitutions=three_by_four_eight_aux_masks(),
    message=(
      "exact nonlinear quotient of the composed 3-by-4 codebook; "
      "exhaustive 2**22-row certificate; auxiliaries=8; "
      "maximum coefficient=13130"
    ),
  )


def three_by_four_seven_aux_masks() -> tuple[int, ...]:
  """Return the learned witnesses of the exact seven-auxiliary 3x4 QUBO."""

  masks = [0] * 7
  for first in range(8):
    for second in range(16):
      row = int(f"{first:03b}{second:04b}{first * second:07b}", 2)
      label = _THREE_BY_FOUR_SEVEN_AUX_LABELS[16 * first + second]
      for coordinate in range(7):
        masks[coordinate] |= (
          (label >> (6 - coordinate)) & 1
        ) << row
  return tuple(masks)


def three_by_four_seven_aux_qubo() -> MultiplicationQuboEncoding:
  """Return the exact learned seven-auxiliary 3-by-4 QUBO."""

  return MultiplicationQuboEncoding(
    n=14,
    nsubs=7,
    coefficients=_atom_coefficients_to_legacy(
      _THREE_BY_FOUR_SEVEN_AUX_ATOM_COEFFICIENTS, 14, 7
    ),
    substitutions=three_by_four_seven_aux_masks(),
    message=(
      "exact second nonlinear quotient of the 3-by-4 codebook; "
      "exhaustive 2**21-row certificate; auxiliaries=7; "
      "maximum coefficient=318412"
    ),
  )


def three_by_four_composed_masks() -> tuple[int, ...]:
  """Return witnesses for the composed nine-auxiliary 3-by-4 QUBO.

  The witnesses are the high three bits of the low 3-by-3 product, its four
  learned code coordinates, and the two carries used when the fourth
  multiplier bit is incorporated.
  """

  masks = [0] * 9
  for first in range(8):
    for second in range(16):
      low_product = first * (second & 0b111)
      label = _THREE_BY_THREE_FOUR_AUX_LABELS[
        8 * first + (second & 0b111)
      ]
      high_bit = (second >> 3) & 1
      carry4 = (
        ((low_product >> 3) & 1) + (first & 1) * high_bit
      ) >> 1
      carry5 = (
        ((low_product >> 4) & 1)
        + ((first >> 1) & 1) * high_bit
        + carry4
      ) >> 1
      values = (
        (low_product >> 5) & 1,
        (low_product >> 4) & 1,
        (low_product >> 3) & 1,
        *((label >> (3 - coordinate)) & 1 for coordinate in range(4)),
        carry4,
        carry5,
      )
      row = int(f"{first:03b}{second:04b}{first * second:07b}", 2)
      for index, value in enumerate(values):
        masks[index] |= int(value) << row
  return tuple(masks)


def three_by_four_composed_qubo() -> MultiplicationQuboEncoding:
  """Return a solver-free nine-auxiliary QUBO for 3-by-4 multiplication.

  A four-auxiliary 3-by-3 QUBO computes the low three multiplier bits.  Its
  low output bits alias the final product and its high three output bits are
  internal wires.  Three exact unit-product balance atoms then incorporate
  the remaining multiplier bit using only two carry wires.  Every summand is
  nonnegative, so their sum is an exact constructive certificate.
  """

  semantic_count = 14
  auxiliary_count = 9
  total = semantic_count + auxiliary_count
  linear = [0] * total
  pairs: dict[tuple[int, int], int] = {}

  # Local order: a2,a1,a0,b2,b1,b0,l5,l4,l3,p2,p1,p0,z0..z3.
  low_map = (
    0, 1, 2, 4, 5, 6, 14, 15, 16, 11, 12, 13, 17, 18, 19, 20,
  )
  low_atom = _THREE_BY_THREE_FOUR_AUX_ATOM_COEFFICIENTS
  for local, global_index in enumerate(low_map):
    linear[global_index] += low_atom[1 + local]
  position = 1 + len(low_map)
  for first in range(len(low_map)):
    for second in range(first + 1, len(low_map)):
      coefficient = low_atom[position]
      if coefficient:
        pair = tuple(sorted((low_map[first], low_map[second])))
        pairs[pair] = pairs.get(pair, 0) + coefficient
      position += 1

  # Product bits are p6..p0 at semantic indices 7..13.  The internal low
  # product bits are l5,l4,l3 at indices 14,15,16; carries are 21,22.
  _add_unit_product_balance_atom(
    linear, pairs, {16: 1, 10: -1, 21: -2}, (2, 3)
  )
  _add_unit_product_balance_atom(
    linear, pairs, {15: 1, 21: 1, 9: -1, 22: -2}, (1, 3)
  )
  _add_unit_product_balance_atom(
    linear, pairs, {14: 1, 22: 1, 8: -1, 7: -2}, (0, 3)
  )

  atom = (
    0,
    *linear,
    *(pairs.get((first, second), 0)
      for first in range(total) for second in range(first + 1, total)),
  )
  return MultiplicationQuboEncoding(
    n=semantic_count,
    nsubs=auxiliary_count,
    coefficients=_atom_coefficients_to_legacy(
      atom, semantic_count, auxiliary_count
    ),
    substitutions=three_by_four_composed_masks(),
    message=(
      "solver-free 3-by-3 learned-codebook plus one-bit carry extension; "
      "auxiliaries=9"
    ),
  )


def schoolbook_multiplication_qubo(
    first_bits: int, second_bits: int
) -> MultiplicationQuboEncoding:
  """Return the exact partial-product baseline with ``r*s - 1`` auxiliaries.

  Every partial product except the least-significant one receives a witness
  bit.  The missing product is identified with the least-significant output
  bit and constrained by the ordinary nonnegative AND penalty.  The complete
  QUBO is

  ``(sum(2**(i+j) * p_ij) - output)**2 + sum(AND penalties)``.

  It is solver-free and manifestly nonnegative.  Its zero set is exactly the
  unsigned multiplication graph.  In particular, the 4-by-4 baseline uses
  15 rather than 16 auxiliary partial products.
  """

  if first_bits <= 0 or second_bits <= 0:
    raise ValueError("factor widths must be positive")
  product_bits = first_bits + second_bits
  semantic_count = 2 * product_bits
  least_pair = (first_bits - 1, second_bits - 1)
  products = tuple(
    (first, second)
    for first in range(first_bits)
    for second in range(second_bits)
    if (first, second) != least_pair
  )
  auxiliary_count = len(products)
  total = semantic_count + auxiliary_count
  atom = [0] * (1 + total + total * (total - 1) // 2)

  def add_linear(variable: int, coefficient: int) -> None:
    atom[1 + variable] += coefficient

  def pair_position(first: int, second: int) -> int:
    if first > second:
      first, second = second, first
    return (
      1 + total
      + first * (2 * total - first - 1) // 2
      + second - first - 1
    )

  def add_pair(first: int, second: int, coefficient: int) -> None:
    if first == second:
      add_linear(first, coefficient)
    else:
      atom[pair_position(first, second)] += coefficient

  # Coefficients of the linear arithmetic identity after replacing p_00 by
  # the least-significant semantic output bit.  Those two unit coefficients
  # cancel, leaving that bit governed by its AND penalty.
  identity = [0] * total
  output_start = product_bits
  for coordinate in range(product_bits):
    output_shift = product_bits - 1 - coordinate
    identity[output_start + coordinate] -= 1 << output_shift
  identity[output_start + product_bits - 1] += 1
  for auxiliary, (first, second) in enumerate(products):
    first_shift = first_bits - 1 - first
    second_shift = second_bits - 1 - second
    identity[semantic_count + auxiliary] += 1 << (first_shift + second_shift)

  # Square the linear identity using x**2=x on the Boolean cube.
  for variable, coefficient in enumerate(identity):
    add_linear(variable, coefficient * coefficient)
  for first in range(total):
    for second in range(first + 1, total):
      add_pair(first, second, 2 * identity[first] * identity[second])

  # Each product witness contributes ab - 2az - 2bz + 3z >= 0.
  for auxiliary, (first, second) in enumerate(products):
    a = first
    b = first_bits + second
    z = semantic_count + auxiliary
    add_pair(a, b, 1)
    add_pair(a, z, -2)
    add_pair(b, z, -2)
    add_linear(z, 3)
  # The shared low output bit is the omitted partial product.
  low_output = output_start + product_bits - 1
  low_a = first_bits - 1
  low_b = first_bits + second_bits - 1
  add_pair(low_a, low_b, 1)
  add_pair(low_a, low_output, -2)
  add_pair(low_b, low_output, -2)
  add_linear(low_output, 3)

  masks = [0] * auxiliary_count
  for first_value in range(1 << first_bits):
    left = tuple(
      (first_value >> shift) & 1 for shift in reversed(range(first_bits))
    )
    for second_value in range(1 << second_bits):
      right = tuple(
        (second_value >> shift) & 1
        for shift in reversed(range(second_bits))
      )
      output = first_value * second_value
      output_row = tuple(
        (output >> shift) & 1 for shift in reversed(range(product_bits))
      )
      row = 0
      for bit in left + right + output_row:
        row = (row << 1) | bit
      for auxiliary, (first, second) in enumerate(products):
        masks[auxiliary] |= (left[first] & right[second]) << row

  return MultiplicationQuboEncoding(
    n=semantic_count,
    nsubs=auxiliary_count,
    coefficients=_atom_coefficients_to_legacy(
      tuple(atom), semantic_count, auxiliary_count
    ),
    substitutions=tuple(masks),
    message=(
      "exact nonnegative schoolbook construction; "
      f"auxiliaries={first_bits}*{second_bits}-1={auxiliary_count}"
    ),
  )


def two_by_k_multiplication_carry_masks(
    second_bits: int,
) -> tuple[int, ...]:
  """Return the ``2*k-3`` zero-witness carry truth tables.

  Rows use the original-variable order ``A, B, A*B`` with all three fields
  big-endian.  Multiplier columns are scanned least-significant first.  The
  first internal carry is Boolean; every later internal carry is in ``0..2``
  and stored as two ordinary binary bits.  The final carry is already present
  in the two most-significant product bits.
  """
  if second_bits < 2:
    raise ValueError("the 2-by-k construction requires k >= 2")
  first_bits = 2
  product_bits = first_bits + second_bits
  masks = [0] * (2 * second_bits - 3)
  for first in range(1 << first_bits):
    for second in range(1 << second_bits):
      row = int(
        f"{first:02b}{second:0{second_bits}b}"
        f"{first * second:0{product_bits}b}",
        2,
      )
      carry = 0
      auxiliary = []
      for column in range(second_bits):
        multiplier_bit = (second >> column) & 1
        carry = (first * multiplier_bit + carry) // 2
        if column == second_bits - 1:
          break
        if column == 0:
          auxiliary.append(carry)
        else:
          auxiliary.extend((carry & 1, (carry >> 1) & 1))
      if len(auxiliary) != len(masks):
        raise AssertionError("2-by-k carry-width accounting failed")
      for index, value in enumerate(auxiliary):
        masks[index] |= int(value) << row
  return tuple(masks)


# Coefficient order: constant, eight linear terms, then the 28 lexicographic
# pair terms.  Tile variables are
#
#   A_msb, A_lsb, B_j, C_in_lsb, C_in_msb,
#   Y_j, C_out_lsb, C_out_msb.
_TWO_BY_K_TILE_COEFFICIENTS = (
  0,
  0, 0, 0, 0, 5, 9, 9, 20,
  0, 7, 1, 1, -6, -8, -7,
  1, 2, 0, -2, 0, -4,
  3, 8, -8, -8, -16,
  5, -4, -1, -7,
  -6, -7, -14,
  6, 12,
  14,
)

# Indexed first by the two-bit multiplicand, then by the encoded carry 0..3.
_TWO_BY_K_CARRY_POTENTIALS = (
  (0, 1, 1, 12),
  (0, 2, 1, 9),
  (0, 0, 1, 5),
  (0, 0, 0, 1),
)


def _two_by_k_tile_energy(values: Sequence[int | bool]) -> int:
  if len(values) != 8:
    raise ValueError("the 2-by-k transition tile has eight variables")
  energy = _TWO_BY_K_TILE_COEFFICIENTS[0]
  position = 1
  for value in values:
    energy += _TWO_BY_K_TILE_COEFFICIENTS[position] * int(value)
    position += 1
  for first in range(8):
    for second in range(first + 1, 8):
      energy += (
        _TWO_BY_K_TILE_COEFFICIENTS[position]
        * int(values[first])
        * int(values[second])
      )
      position += 1
  if position != len(_TWO_BY_K_TILE_COEFFICIENTS):
    raise AssertionError("2-by-k tile coefficient count is inconsistent")
  return energy


def verify_two_by_k_tile_certificate() -> bool:
  """Verify the finite potential proof for every multiplier width.

  If ``R = tile + potential(carry_in) - potential(carry_out)``, all 256
  transitions for each multiplicand have ``R >= 0``.  Along a multiplier,
  potentials telescope.  The reachability check additionally proves that an
  invalid zero-reduced-cost path can never terminate at zero potential.
  """
  for first in range(4):
    potential = _TWO_BY_K_CARRY_POTENTIALS[first]
    zero_edges = []
    for carry_in, multiplier, output, carry_out in itertools.product(
        range(4), (0, 1), (0, 1), range(4)
    ):
      values = (
        (first >> 1) & 1,
        first & 1,
        multiplier,
        carry_in & 1,
        (carry_in >> 1) & 1,
        output,
        carry_out & 1,
        (carry_out >> 1) & 1,
      )
      reduced = (
        _two_by_k_tile_energy(values)
        + potential[carry_in]
        - potential[carry_out]
      )
      if reduced < 0:
        return False
      arithmetic = (
        carry_in <= 2
        and carry_out <= 2
        and first * multiplier + carry_in == output + 2 * carry_out
      )
      if reduced == 0:
        zero_edges.append((carry_in, carry_out, arithmetic))

    reachable = {(0, False)}
    while True:
      extended = set(reachable)
      for carry_in, bad in reachable:
        for edge_in, carry_out, arithmetic in zero_edges:
          if edge_in == carry_in:
            extended.add((carry_out, bad or not arithmetic))
      if extended == reachable:
        break
      reachable = extended
    if any(bad and potential[carry] == 0 for carry, bad in reachable):
      return False
  return True


def _assemble_two_by_k_coefficients(
    second_bits: int,
) -> tuple[int, int, tuple[int, ...]]:
  """Assemble the coefficients without materializing truth-table masks."""
  if second_bits < 2:
    raise ValueError("the 2-by-k construction requires k >= 2")
  if not verify_two_by_k_tile_certificate():
    raise AssertionError("the finite 2-by-k tile certificate failed")
  first_bits = 2
  product_bits = first_bits + second_bits
  n = 2 * product_bits
  nsubs = 2 * second_bits - 3
  total = n + nsubs
  linear = [0] * total
  pairs: dict[tuple[int, int], int] = {}
  constant = 0

  def carry_variables(stage: int) -> tuple[int | None, int | None]:
    if stage == 0:
      return None, None
    if stage == second_bits:
      output_start = first_bits + second_bits
      return output_start + 1, output_start
    if stage == 1:
      return n, None
    start = 1 + 2 * (stage - 2)
    return n + start, n + start + 1

  tile = _TWO_BY_K_TILE_COEFFICIENTS
  for column in range(second_bits):
    carry_in = carry_variables(column)
    carry_out = carry_variables(column + 1)
    mapping = (
      0,
      1,
      first_bits + second_bits - 1 - column,
      carry_in[0],
      carry_in[1],
      n - 1 - column,
      carry_out[0],
      carry_out[1],
    )
    constant += tile[0]
    position = 1
    for variable in mapping:
      if variable is not None:
        linear[variable] += tile[position]
      position += 1
    for first in range(8):
      for second in range(first + 1, 8):
        coefficient = tile[position]
        position += 1
        first_variable = mapping[first]
        second_variable = mapping[second]
        if (
            coefficient == 0
            or first_variable is None
            or second_variable is None
        ):
          continue
        if first_variable == second_variable:
          linear[first_variable] += coefficient
        else:
          key = tuple(sorted((first_variable, second_variable)))
          pairs[key] = pairs.get(key, 0) + coefficient

  coefficients = (
    *linear[:n],
    *(pairs.get((first, second), 0)
      for first in range(n) for second in range(first + 1, n)),
    *(pairs.get((original, n + auxiliary), 0)
      for auxiliary in range(nsubs) for original in range(n)),
    *linear[n:],
    *(pairs.get((n + first, n + second), 0)
      for first in range(nsubs) for second in range(first + 1, nsubs)),
    constant,
  )
  expected = total * (total + 1) // 2 + 1
  if len(coefficients) != expected:
    raise AssertionError("assembled 2-by-k QUBO has the wrong dimension")
  return n, nsubs, tuple(coefficients)


def two_by_k_carry_qubo(second_bits: int) -> MultiplicationQuboEncoding:
  """Construct an ideal QUBO for unsigned 2-by-k multiplication.

  The auxiliary count is exactly ``2*k-3``.  One fixed 37-coefficient tile is
  summed over all multiplier columns, and the final carry aliases the two most
  significant product bits.  Correctness for every ``k >= 2`` follows from
  :func:`verify_two_by_k_tile_certificate`.

  This complete result includes integer truth-table masks for the carry
  witnesses, whose representation is necessarily exponential in the number
  of original bits.  Use :func:`two_by_k_direct_qubo_coefficients` when only
  the width-independent direct coefficient construction is needed.
  """
  n, nsubs, coefficients = _assemble_two_by_k_coefficients(second_bits)
  return MultiplicationQuboEncoding(
    n=n,
    nsubs=nsubs,
    coefficients=coefficients,
    substitutions=two_by_k_multiplication_carry_masks(second_bits),
    message=(
      "solver-free width-independent carry-tile construction; "
      f"auxiliaries={nsubs}"
    ),
  )


def two_by_k_direct_qubo_coefficients(second_bits: int) -> tuple[int, ...]:
  """Return the direct ``2*k-3`` QUBO coefficient vector in polynomial time.

  This path deliberately does not construct the exponentially represented
  carry truth-table masks.
  """
  return _assemble_two_by_k_coefficients(second_bits)[2]

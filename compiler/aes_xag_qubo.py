"""Published AES S-box XOR--AND graphs compiled to exact QUBOs.

The 29-AND certificate is the normalized graph released with
https://umizame.github.io/S-box_29-AND/.  Mask bit zero is the affine
constant, bits 1--8 are the most-significant-first AES input bits, and later
bits are preceding AND outputs in program order.
"""

from __future__ import annotations

from functools import lru_cache

from .gf2_circuit_qubo import aes_sbox_permutation
from .xag_qubo import XAGQubo, compile_xag_qubo, evaluate_xag


__all__ = [
  "AES29_GATE_MASKS",
  "AES29_OUTPUT_MASKS",
  "aes_sbox_29_qubo",
  "aes_sbox_29_xag",
  "aes_sbox_nist32_qubo",
  "aes_inverse_sbox_nist34_qubo",
  "rebase_xag_products",
  "verify_aes_sbox_29_qubo",
  "verify_aes_xag_qubo",
]


AES29_GATE_MASKS = (
  (0x1E4, 0x10E),
  (0x10C, 0x18C),
  (0x0E8, 0x082),
  (0x1B2, 0x1CE),
  (0x0B2, 0x0D2),
  (0x100, 0x11C),
  (0x056, 0x0C0),
  (0x1BE, 0x15E),
  (0x1E8, 0x19E),
  (0x1ECF6, 0x1D06A),
  (0x2B60A, 0x730EA),
  (0x75AFC, 0x2E080),
  (0x330EA, 0x140000),
  (0xB5AFC, 0x2730EA),
  (0x42B7EC, 0xB5A94),
  (0x42B76E, 0xB5B9A),
  (0x49ED92, 0xB5AFE),
  (0x42B662, 0xB5B72),
  (0x49EC9E, 0xB5B1A),
  (0x21D0A4, 0x32E1E0),
  (0x21D1B8, 0x32E02E),
  (0x133138, 0x32E1FC),
  (0x21D10A, 0x32E12E),
  (0x13318A, 0x32E04E),
  (0x636748, 0x39BB74),
  (0x6366D6, 0x39BBB4),
  (0x5ADCAA, 0x39BB02),
  (0x636768, 0x39BA5C),
  (0x5ADD14, 0x39BB54),
)

AES29_OUTPUT_MASKS = (
  0x2491BA35CE,
  0x257BBA3B95,
  0x2E6532EE01,
  0x19DBBA4B98,
  0x189EBA357C,
  0x0C0332E152,
  0x0DB00B2BF9,
  0x19B508A44B,
)

# NIST aes-sbox-fwd-g113-a32-d27-ad6.slp, normalized by absorbing its
# 77 XOR and four XNOR gates into affine masks.
_NIST32_GATE_MASKS = (
  (0xD2, 0xB2), (0x1CE, 0x1B2), (0x11C, 0x100), (0x82, 0xE8),
  (0x18C, 0x10C), (0x10E, 0x1E4), (0x12, 0xE4), (0x50, 0x5A),
  (0x42, 0xBE), (0x186F6, 0x1B06A), (0x30C0A, 0x6D0EA),
  (0x68AFC, 0x36080), (0x2D0EA, 0x140000), (0xA8AFC, 0x26D0EA),
  (0x21B06A, 0xB2), (0x336080, 0x1B2), (0x12D0EA, 0x100),
  (0x4986F6, 0xE8), (0x430C0A, 0x10C), (0xA8AFC, 0x1E4),
  (0x185A16, 0xE4), (0x68369C, 0x5A), (0x706C8A, 0xBE),
  (0x21B06A, 0xD2), (0x336080, 0x1CE), (0x12D0EA, 0x11C),
  (0x4986F6, 0x82), (0x430C0A, 0x18C), (0xA8AFC, 0x10E),
  (0x185A16, 0x12), (0x68369C, 0x50), (0x706C8A, 0x42),
)
_NIST32_OUTPUT_MASKS = (
  0xC36C000000, 0xC361800001, 0x168A2800001, 0xC30D800000,
  0xC31B000000, 0xEECE800000, 0xD8D8000001, 0xD816800001,
)
_NIST32_QUBO_PRODUCT_MODES = (
  2, 0, 0, 3, 10, 0, 0, 0, 0, 3, 4, 2, 7, 4, 0, 0,
  0, 0, 0, 0, 0, 0, 0, 7, 0, 0, 0, 0, 0, 0, 0, 0,
)

# NIST aes-sbox-rev-g121-a34-d21-ad4.slp, in the same convention.
_NIST34_INVERSE_GATE_MASKS = (
  (0x187, 0x5C), (0x12, 0x17), (0x195, 0x4B), (0x1B0, 0xAD),
  (0x15, 0x131), (0x1A5, 0x19C), (0x30, 0x1D7), (0x37, 0xF1),
  (0x7, 0x126), (0x1B11D, 0x187E7), (0x6D039, 0x30CC6),
  (0x68B21, 0x36124), (0x187E7, 0x2D039), (0x30CC6, 0x200000),
  (0x28B21, 0x1B11D), (0x36124, 0x800000), (0x115B11D, 0x5C),
  (0x1076124, 0x17), (0x12D039, 0x4B), (0x4D87E7, 0xAD),
  (0x470CC6, 0x131), (0xA8B21, 0x19C), (0x185B18, 0x1D7),
  (0x15836FA, 0xF1), (0x1406DE2, 0x126), (0x115B11D, 0x187),
  (0x1076124, 0x12), (0x12D039, 0x195), (0x4D87E7, 0x1B0),
  (0x470CC6, 0x15), (0xA8B21, 0x1A5), (0x185B18, 0x30),
  (0x15836FA, 0x37), (0x1406DE2, 0x7),
)
_NIST34_INVERSE_OUTPUT_MASKS = (
  0x362D0000000, 0x5CEBC000000, 0x3BABC000000, 0x3628A000000,
  0x579EA000000, 0x362E6000000, 0x361B0000000, 0x51400000000,
)


def _decode_mask(mask: int) -> tuple[tuple[int, ...], int]:
  """Decode constant/input/AND mask bits into the XAG compiler convention."""

  return (
    tuple(bit - 1 for bit in range(1, mask.bit_length())
          if mask & (1 << bit)),
    mask & 1,
  )


def rebase_xag_products(
    gate_masks,
    output_masks,
    modes,
):
  """Apply one of 12 exact affine GF(2) product bases at every AND.

  Mode zero retains ``ab``.  Mode one stores ``a(a+b)=ab+a`` and mode two
  stores ``b(a+b)=ab+b``.  The remaining modes complement one or both affine
  factors.  Original AND registers are expanded into the new basis as the
  graph is traversed, so all downstream factors and outputs stay identical.
  """

  # Each entry gives (constant, a coefficient, b coefficient) for two affine
  # forms with independent linear parts.  Their product contains ``ab`` with
  # coefficient one and differs from it only by an affine expression.
  linear_pairs = (
    ((0, 1, 0), (0, 0, 1)),
    ((0, 1, 0), (0, 1, 1)),
    ((0, 0, 1), (0, 1, 1)),
  )
  product_bases = list(linear_pairs)
  for first, second in linear_pairs:
    for first_constant, second_constant in ((1, 0), (0, 1), (1, 1)):
      product_bases.append((
        (first_constant, first[1], first[2]),
        (second_constant, second[1], second[2]),
      ))
  if len(modes) != len(gate_masks) or any(
      not 0 <= mode < len(product_bases) for mode in modes
  ):
    raise ValueError("each XAG gate needs a product-basis mode in range(12)")
  expansions = [1 << (index + 1) for index in range(8)]
  rebased_gates = []

  def expand(mask):
    result = mask & 1
    for index, expression in enumerate(expansions):
      if mask & (1 << (index + 1)):
        result ^= expression
    if mask >> (len(expansions) + 1):
      raise ValueError("an XAG mask refers to a future register")
    return result

  for gate_index, ((left_mask, right_mask), mode) in enumerate(
      zip(gate_masks, modes)
  ):
    left = expand(left_mask)
    right = expand(right_mask)
    new_register = 1 << (9 + gate_index)
    first, second = product_bases[mode]

    def affine_form(specification):
      constant, left_coefficient, right_coefficient = specification
      return (
        constant
        ^ (left if left_coefficient else 0)
        ^ (right if right_coefficient else 0)
      )

    factors = (affine_form(first), affine_form(second))
    first_constant, first_left, first_right = first
    second_constant, second_left, second_right = second
    offset_constant = first_constant & second_constant
    offset_left = (
      (first_constant & second_left)
      ^ (second_constant & first_left)
      ^ (first_left & second_left)
    )
    offset_right = (
      (first_constant & second_right)
      ^ (second_constant & first_right)
      ^ (first_right & second_right)
    )
    old_product = (
      new_register
      ^ offset_constant
      ^ (left if offset_left else 0)
      ^ (right if offset_right else 0)
    )
    rebased_gates.append(factors)
    expansions.append(old_product)
  return tuple(rebased_gates), tuple(expand(mask) for mask in output_masks)


def aes_sbox_29_xag():
  """Return canonical supports/constants for the published 29-AND graph."""

  gates = []
  gate_constants = []
  for gate_index, (left_mask, right_mask) in enumerate(AES29_GATE_MASKS):
    left, left_constant = _decode_mask(left_mask)
    right, right_constant = _decode_mask(right_mask)
    available = 8 + gate_index
    if any(index >= available for index in left + right):
      raise AssertionError("the AES29 certificate uses a future AND register")
    gates.append((left, right))
    gate_constants.append((left_constant, right_constant))
  outputs_and_constants = tuple(
    _decode_mask(mask) for mask in AES29_OUTPUT_MASKS
  )
  return (
    tuple(gates),
    tuple(support for support, _ in outputs_and_constants),
    tuple(gate_constants),
    tuple(constant for _, constant in outputs_and_constants),
  )


def _masked_xag(gate_masks, output_masks):
  gates = []
  gate_constants = []
  for gate_index, (left_mask, right_mask) in enumerate(gate_masks):
    left, left_constant = _decode_mask(left_mask)
    right, right_constant = _decode_mask(right_mask)
    if any(index >= 8 + gate_index for index in left + right):
      raise AssertionError("an XAG certificate uses a future AND register")
    gates.append((left, right))
    gate_constants.append((left_constant, right_constant))
  decoded_outputs = tuple(_decode_mask(mask) for mask in output_masks)
  return (
    tuple(gates),
    tuple(support for support, _ in decoded_outputs),
    tuple(gate_constants),
    tuple(constant for _, constant in decoded_outputs),
  )


def _compile_masked_xag(gate_masks, output_masks):
  gates, outputs, gate_constants, output_constants = _masked_xag(
    gate_masks, output_masks
  )
  return compile_xag_qubo(
    8,
    gates,
    outputs,
    gate_constants=gate_constants,
    output_constants=output_constants,
    optimize_output_basis=True,
  )


@lru_cache(maxsize=1)
def aes_sbox_nist32_qubo() -> XAGQubo:
  """Compile the QUBO-optimized product basis of NIST's 32-AND S-box."""

  rebased = rebase_xag_products(
    _NIST32_GATE_MASKS,
    _NIST32_OUTPUT_MASKS,
    _NIST32_QUBO_PRODUCT_MODES,
  )
  return _compile_masked_xag(*rebased)


@lru_cache(maxsize=1)
def aes_inverse_sbox_nist34_qubo() -> XAGQubo:
  """Compile NIST's 34-AND/87-affine-gate inverse AES S-box."""

  return _compile_masked_xag(
    _NIST34_INVERSE_GATE_MASKS, _NIST34_INVERSE_OUTPUT_MASKS
  )


@lru_cache(maxsize=1)
def aes_sbox_29_qubo() -> XAGQubo:
  """Compile the normalized 29-AND AES S-box to an exact integer QUBO."""

  gates, outputs, gate_constants, output_constants = aes_sbox_29_xag()
  return compile_xag_qubo(
    8,
    gates,
    outputs,
    gate_constants=gate_constants,
    output_constants=output_constants,
    optimize_output_basis=True,
  )


def verify_aes_sbox_29_qubo(
    encoding: XAGQubo | None = None,
) -> tuple[bool, str]:
  """Check the circuit table, all zero-energy traces, and dominance proof."""

  if encoding is None:
    encoding = aes_sbox_29_qubo()
  if len(encoding.gate_supports) != 29:
    return False, "the published construction does not contain 29 AND gates"
  if (
      encoding.xor_ranges
      and 2 * encoding.range_penalty_weight <= encoding.atom_absolute_bound
  ):
    return False, "the affine range penalty does not dominate the AND atoms"
  expected = aes_sbox_permutation()
  for value, target in enumerate(expected):
    inputs = tuple((value >> shift) & 1 for shift in reversed(range(8)))
    outputs = evaluate_xag(
      inputs,
      encoding.gate_supports,
      encoding.output_supports,
      gate_constants=encoding.gate_constants,
      output_constants=encoding.output_constants,
    )
    actual = sum(bit << shift for bit, shift in zip(outputs, reversed(range(8))))
    if actual != target:
      return False, (
        f"the circuit maps {value:02x} to {actual:02x}, expected {target:02x}"
      )
    witness = encoding.satisfying_assignment(inputs)
    if encoding.energy(witness) != 0:
      return False, f"the satisfying trace for input {value:02x} is nonzero"
  return (
    True,
    "verified all 256 FIPS mappings and zero-energy traces; the local AND "
    "penalty and affine-range dominance certificate prove global exactness",
  )


def verify_aes_xag_qubo(
    encoding: XAGQubo,
    *,
    inverse: bool = False,
) -> tuple[bool, str]:
  """Verify an AES forward or inverse XAG QUBO on its complete domain."""

  forward = aes_sbox_permutation()
  if inverse:
    expected = [0] * 256
    for source, target in enumerate(forward):
      expected[target] = source
  else:
    expected = forward
  if (
      encoding.xor_ranges
      and 2 * encoding.range_penalty_weight <= encoding.atom_absolute_bound
  ):
    return False, "the affine range penalty does not dominate the AND atoms"
  for value, target in enumerate(expected):
    inputs = tuple((value >> shift) & 1 for shift in reversed(range(8)))
    actual_bits = evaluate_xag(
      inputs,
      encoding.gate_supports,
      encoding.output_supports,
      gate_constants=encoding.gate_constants,
      output_constants=encoding.output_constants,
    )
    actual = sum(
      bit << shift for bit, shift in zip(actual_bits, reversed(range(8)))
    )
    if actual != target:
      return False, f"{value:02x} maps to {actual:02x}, expected {target:02x}"
    witness = encoding.satisfying_assignment(inputs)
    if encoding.energy(witness) != 0:
      return False, f"the satisfying trace for {value:02x} is nonzero"
  return True, "verified all 256 mappings and exact zero-energy traces"

"""Load and exhaustively verify quotient/log modular-leaf certificates."""

from __future__ import annotations

import itertools
import json
from pathlib import Path
import re
from typing import Any, Mapping

from .global_exposure_qubo import FixedWitnessQubo, verify_fixed_witness_qubo
from .ntt_multiplication_qubo import SparseQubo

__all__ = [
  "load_modular_quotient_leaf_certificate",
  "modular_quotient_leaf_sparse_qubo",
  "verify_modular_quotient_leaf_certificate",
]


def _encode_bounded(value: int, weights: tuple[int, ...]) -> tuple[int, ...]:
  if not weights:
    if value:
      raise ValueError("a zero-width word cannot encode a nonzero value")
    return ()
  prefix = sum(weights[:-1])
  final = int(value > prefix)
  remainder = value - final * weights[-1]
  bits = tuple(
    (remainder >> bit) & 1 for bit in range(len(weights) - 1)
  ) + (final,)
  if sum(bit * weight for bit, weight in zip(bits, weights)) != value:
    raise ValueError("certificate contains an invalid bounded-word value")
  return bits


def load_modular_quotient_leaf_certificate(
    path: str | Path,
) -> dict[str, Any]:
  return json.loads(Path(path).read_text(encoding="utf-8"))


def modular_quotient_leaf_sparse_qubo(
    payload: Mapping[str, Any], *, prefix: str = "leaf",
) -> SparseQubo:
  """Turn a SAT certificate into a named adjacency-list QUBO."""
  result = payload.get("result", {})
  coefficients = result.get("coefficients")
  if result.get("status") != "sat" or coefficients is None:
    raise ValueError("certificate does not contain a SAT coefficient vector")
  width = len(payload["residue_weights"])
  input_count = int(result["input_count"])
  auxiliary_count = int(result["auxiliary_count"])
  if input_count != 2 * width:
    raise ValueError("certificate residue and input widths disagree")
  variables = tuple(
    [f"{prefix}_x{bit}" for bit in range(width)]
    + [f"{prefix}_y{bit}" for bit in range(width)]
    + [f"{prefix}_h{bit}" for bit in range(auxiliary_count)]
  )
  expected = 1 + len(variables) + len(variables) * (len(variables) - 1) // 2
  if len(coefficients) != expected:
    raise ValueError("certificate coefficient vector has the wrong length")
  linear = tuple(map(int, coefficients[1:1 + len(variables)]))
  quadratic = []
  position = 1 + len(variables)
  for first in range(len(variables)):
    for second in range(first + 1, len(variables)):
      value = int(coefficients[position])
      if value:
        quadratic.append((first, second, value))
      position += 1
  return SparseQubo(
    variables,
    input_count,
    int(coefficients[0]),
    linear,
    tuple(quadratic),
  )


def verify_modular_quotient_leaf_certificate(
    payload: Mapping[str, Any],
) -> tuple[bool, str]:
  """Regenerate every witness and exhaustively check a stored certificate."""
  if payload.get("format") != "cryptoqubo.modular-quotient-leaf.v1":
    return False, "unsupported modular quotient leaf format"
  result_payload = payload.get("result", {})
  coefficients = result_payload.get("coefficients")
  if result_payload.get("status") != "sat" or coefficients is None:
    return False, "certificate does not contain a SAT coefficient vector"

  modulus = int(payload["modulus"])
  target = int(payload["target"]) % modulus
  residue_weights = tuple(map(int, payload["residue_weights"]))
  quotient_weights = tuple(map(int, payload["quotient_weights"]))
  exponent_positions = tuple(map(int, payload.get(
    "exponent_positions",
    range(len(payload.get("exponent_weights", ()))),
  )))
  exponent_linear_masks = payload.get("exponent_linear_masks")
  if exponent_linear_masks is not None:
    exponent_linear_masks = tuple(map(int, exponent_linear_masks))
  witness_kind = str(payload["witness"])
  exponent_code = str(payload.get("exponent_code", "binary"))
  exponent_offset = int(payload.get("exponent_offset", 0)) % (modulus - 1)
  stored_scale = payload.get("scale", 2)
  scale = int(2 if stored_scale is None else stored_scale) % modulus
  products = tuple(
    (int(first), int(second))
    for first, second in payload.get("correction_products", ())
  )
  color_by_pair = {
    (int(first), int(second)): int(color)
    for first, second, color in payload.get("color_witnesses", ())
  }
  state_bits = int(payload.get("state_bits", 2))
  state_expression = payload.get("state_expression")
  state_products = None
  if witness_kind in ("visible_monomial", "visible_quadratic"):
    parsed_products = []
    for term in str(state_expression).split("^"):
      match = re.fullmatch(r"([xyq])(\d+)\*([xyq])(\d+)", term)
      if match is None:
        return False, "visible quadratic state expression is invalid"
      parsed_products.append((
        (match.group(1), int(match.group(2))),
        (match.group(3), int(match.group(4))),
      ))
    if witness_kind == "visible_monomial" and len(parsed_products) != 1:
      return False, "visible monomial state must contain exactly one product"
    state_products = tuple(parsed_products)
  width = len(residue_weights)
  input_count = 2 * width
  rows = tuple(itertools.product((0, 1), repeat=input_count))

  def values(row: tuple[int, ...]) -> tuple[int, int]:
    return (
      sum(bit * weight for bit, weight in zip(
        row[:width], residue_weights
      )),
      sum(bit * weight for bit, weight in zip(
        row[width:], residue_weights
      )),
    )

  predicate = tuple(
    first < modulus and second < modulus
    and first * second % modulus == target
    for row in rows for first, second in (values(row),)
  )
  care = tuple(
    first < modulus and second < modulus
    for row in rows for first, second in (values(row),)
  )

  logarithms: dict[int, int] = {}
  if witness_kind in ("exponent", "both"):
    root = int(payload["primitive_root"])
    logarithms = {
      pow(root, exponent, modulus): exponent
      for exponent in range(modulus - 1)
    }
    if len(logarithms) != modulus - 1:
      return False, "stored primitive root does not generate every unit"

  auxiliary_rows: list[tuple[int, ...]] = []
  folded = exponent_code.startswith("folded")
  gray = exponent_code.endswith("gray")
  for row in rows:
    first, second = values(row)
    bits: tuple[int, ...] = ()
    quotient_bits: tuple[int, ...] = ()
    if witness_kind in (
        "quotient", "both", "scaled", "four_color", "visible_monomial",
        "visible_quadratic",
    ):
      quotient = min(
        max(0, (first * second - target) // modulus),
        max(0, modulus - 2),
      )
      quotient_bits = _encode_bounded(quotient, quotient_weights)
      bits += quotient_bits
    if witness_kind in ("exponent", "both"):
      exponent = logarithms.get(first, 0)
      exponent = (exponent + exponent_offset) % (modulus - 1)
      if folded:
        exponent = min(exponent, modulus - 1 - exponent)
      if gray:
        exponent ^= exponent >> 1
      bits += (
        tuple((exponent & mask).bit_count() & 1
              for mask in exponent_linear_masks)
        if exponent_linear_masks is not None else
        tuple((exponent >> bit) & 1 for bit in exponent_positions)
      )
    if witness_kind == "scaled":
      scaled = (scale * first) % modulus
      bits += tuple((scaled >> bit) & 1 for bit in range(width))
    if witness_kind == "four_color":
      color = color_by_pair.get((first, second), 0)
      bits += tuple(
        (color >> (state_bits - 1 - index)) & 1
        for index in range(state_bits)
      )
    if witness_kind in ("visible_monomial", "visible_quadratic"):
      def coordinate(item: tuple[str, int]) -> int:
        family, index = item
        source = (
          row[:width] if family == "x" else
          row[width:] if family == "y" else
          quotient_bits
        )
        if not 0 <= index < len(source):
          raise ValueError("visible monomial coordinate is out of range")
        return int(source[index])

      try:
        state = 0
        for first_coordinate, second_coordinate in state_products:
          state ^= coordinate(first_coordinate) * coordinate(second_coordinate)
        bits += (state,)
      except ValueError as error:
        return False, str(error)
    bits += tuple(row[left] * row[width + right]
                  for left, right in products)
    auxiliary_rows.append(bits)

  auxiliary_count = int(result_payload["auxiliary_count"])
  if any(len(bits) != auxiliary_count for bits in auxiliary_rows):
    return False, "reconstructed witness width differs from stored result"
  columns = tuple(
    tuple(bits[index] for bits in auxiliary_rows)
    for index in range(auxiliary_count)
  )
  result = FixedWitnessQubo(
    "sat",
    int(result_payload["input_count"]),
    auxiliary_count,
    tuple(map(int, coefficients)),
    columns,
    int(result_payload.get("iterations", 0)),
    int(result_payload.get("cuts", 0)),
    float(result_payload.get("elapsed", 0.0)),
    str(result_payload.get("message", "stored certificate")),
  )
  return verify_fixed_witness_qubo(
    predicate,
    result,
    care_mask=care if payload.get("out_of_range_is_dont_care") else None,
  )

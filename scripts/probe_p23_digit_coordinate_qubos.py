#!/usr/bin/env python3
"""Probe non-radix digit coordinate systems for xy=1 (mod 23).

The experiment compares total redundant decoders (every Boolean word maps to
a residue) with canonical constrained codebooks (non-codewords are invalid).
The latter builds code legality directly into the ideal-QUBO truth table.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.scan_modular_basis_pair_catalog import (
  polish_coefficients,
  qubo_features,
  solve_pair,
  verify,
)

MODULUS = 23


def word_bits(word: int, width: int) -> tuple[int, ...]:
  return tuple((word >> bit) & 1 for bit in range(width))


def bits_word(bits: tuple[int, ...]) -> int:
  return sum(int(bit) << index for index, bit in enumerate(bits))


def gray_decode(word: int, width: int) -> int:
  value = 0
  prefix = 0
  for bit in reversed(range(width)):
    prefix ^= (word >> bit) & 1
    value |= prefix << bit
  return value


def balanced_digits(value: int, radix: int, count: int) -> tuple[int, ...]:
  digits = []
  current = int(value)
  for _ in range(count):
    remainder = current % radix
    if remainder > radix // 2:
      remainder -= radix
    digits.append(remainder)
    current = (current - remainder) // radix
  if current:
    raise ValueError("digit count is insufficient")
  return tuple(digits)


def sign_magnitude_digit(digit: int, magnitude_bits: int) -> tuple[int, ...]:
  magnitude = abs(int(digit))
  if magnitude >= 1 << magnitude_bits:
    raise ValueError("magnitude does not fit")
  return (
    int(digit < 0),
    *(magnitude >> bit & 1 for bit in range(magnitude_bits)),
  )


def naf_digits(value: int, count: int) -> tuple[int, ...]:
  sign = -1 if value < 0 else 1
  current = abs(int(value))
  digits = []
  while current:
    if current & 1:
      digit = 2 - current % 4
      current -= digit
      digits.append(sign * digit)
    else:
      digits.append(0)
    current //= 2
  digits.extend([0] * (count - len(digits)))
  if len(digits) > count:
    raise ValueError("NAF width is insufficient")
  return tuple(digits)


def canonical_decoder(
    width: int, encoder,
) -> np.ndarray:
  decoder = np.full(1 << width, -1, dtype=np.int16)
  for residue in range(MODULUS):
    word = bits_word(tuple(map(int, encoder(residue))))
    if decoder[word] != -1:
      raise ValueError("canonical encoder collision")
    decoder[word] = residue
  return decoder


def decoder(name: str) -> tuple[np.ndarray, dict]:
  if name == "binary-total":
    values = np.asarray([word % MODULUS for word in range(32)], dtype=np.int16)
    return values, {
      "width": 5, "kind": "total",
      "equivalent_additive_basis": [1, 2, 4, 8, 16],
    }
  if name == "binary-range":
    values = np.asarray([word if word < MODULUS else -1 for word in range(32)], dtype=np.int16)
    return values, {"width": 5, "kind": "constrained"}
  if name == "gray-total":
    values = np.asarray([
      gray_decode(word, 5) % MODULUS for word in range(32)
    ], dtype=np.int16)
    return values, {"width": 5, "kind": "total"}
  if name == "gray-range":
    values = np.asarray([
      value if value < MODULUS else -1
      for value in (gray_decode(word, 5) for word in range(32))
    ], dtype=np.int16)
    return values, {"width": 5, "kind": "constrained"}
  if name == "booth4-total":
    table = (0, 1, 1, 2, -2, -1, -1, 0)
    values = []
    for word in range(1 << 9):
      digits = [table[(word >> (3 * index)) & 7] for index in range(3)]
      values.append(sum(digit * 4**index for index, digit in enumerate(digits)) % MODULUS)
    basis = [weight for place in (1, 4, 16)
             for weight in (place, place, -2 * place)]
    return np.asarray(values, dtype=np.int16), {
      "width": 9, "kind": "total",
      "equivalent_additive_basis": basis,
    }
  if name == "booth4-canonical":
    def encode(residue):
      digits = balanced_digits(residue, 4, 3)
      return tuple(bit for digit in digits for bit in sign_magnitude_digit(digit, 2))
    return canonical_decoder(9, encode), {"width": 9, "kind": "constrained"}
  if name == "booth8-total":
    table = (0, 1, 1, 2, 2, 3, 3, 4, -4, -3, -3, -2, -2, -1, -1, 0)
    values = []
    for word in range(1 << 8):
      digits = [table[(word >> (4 * index)) & 15] for index in range(2)]
      values.append(sum(digit * 8**index for index, digit in enumerate(digits)) % MODULUS)
    basis = [weight for place in (1, 8)
             for weight in (place, place, 2 * place, -4 * place)]
    return np.asarray(values, dtype=np.int16), {
      "width": 8, "kind": "total",
      "equivalent_additive_basis": basis,
    }
  if name == "booth8-canonical":
    def encode(residue):
      digits = balanced_digits(residue, 8, 2)
      return tuple(bit for digit in digits for bit in sign_magnitude_digit(digit, 3))
    return canonical_decoder(8, encode), {"width": 8, "kind": "constrained"}
  if name == "naf-total":
    table = (0, 1, -1, 0)
    values = []
    for word in range(1 << 10):
      digits = [table[(word >> (2 * index)) & 3] for index in range(5)]
      values.append(sum(digit << index for index, digit in enumerate(digits)) % MODULUS)
    basis = [weight for place in (1, 2, 4, 8, 16)
             for weight in (place, -place)]
    return np.asarray(values, dtype=np.int16), {
      "width": 10, "kind": "total",
      "equivalent_additive_basis": basis,
    }
  if name == "naf-canonical":
    def encode(residue):
      centered = residue if residue <= MODULUS // 2 else residue - MODULUS
      return tuple(
        bit for digit in naf_digits(centered, 5)
        for bit in (int(digit > 0), int(digit < 0))
      )
    return canonical_decoder(10, encode), {"width": 10, "kind": "constrained"}
  if name == "carry-save-total":
    values = []
    for word in range(1 << 10):
      low = word & 31
      high = word >> 5
      values.append((low + high) % MODULUS)
    return np.asarray(values, dtype=np.int16), {
      "width": 10, "kind": "total",
      "equivalent_additive_basis": [1, 2, 4, 8, 16] * 2,
    }
  if name == "zeckendorf-total":
    basis = [1, 2, 3, 5, 8, 13, 21]
    values = np.asarray([
      sum(weight * ((word >> bit) & 1)
          for bit, weight in enumerate(basis)) % MODULUS
      for word in range(1 << len(basis))
    ], dtype=np.int16)
    return values, {
      "width": len(basis), "kind": "total",
      "equivalent_additive_basis": basis,
    }
  if name == "zeckendorf-canonical":
    basis = (1, 2, 3, 5, 8, 13, 21)
    def encode(residue):
      remaining = int(residue)
      bits = [0] * len(basis)
      for index in reversed(range(len(basis))):
        if basis[index] <= remaining:
          bits[index] = 1
          remaining -= basis[index]
      if remaining:
        raise AssertionError("Zeckendorf greedy encoder failed")
      return tuple(bits)
    return canonical_decoder(len(basis), encode), {
      "width": len(basis), "kind": "constrained",
      "automaton": "no-adjacent-ones",
    }
  raise ValueError(f"unknown encoding {name!r}")


def relation(decoder_values: np.ndarray) -> tuple[np.ndarray, list[np.ndarray]]:
  width = int(len(decoder_values)).bit_length() - 1
  row_count = 1 << (2 * width)
  rows = np.arange(row_count, dtype=np.uint64)
  left = decoder_values[(rows & ((1 << width) - 1)).astype(np.int64)]
  right = decoder_values[(rows >> width).astype(np.int64)]
  valid = (
    (left >= 0) & (right >= 0)
    & ((left.astype(np.int64) * right.astype(np.int64)) % MODULUS == 1)
  )
  valid_rows = np.flatnonzero(valid)
  grouped = defaultdict(list)
  for row in valid_rows:
    grouped[(int(left[row]), int(right[row]))].append(int(row))
  groups = [np.asarray(grouped[key], dtype=np.int64) for key in sorted(grouped)]
  return valid_rows, groups


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("encoding")
  parser.add_argument("--relaxation-timeout", type=float, default=20.0)
  parser.add_argument("--integer-timeout", type=float, default=30.0)
  parser.add_argument("--polish-timeout", type=float, default=20.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--seed", type=int, default=20260813)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  decoded, metadata = decoder(args.encoding)
  width = int(metadata["width"])
  variable_count = 2 * width
  words = np.arange(1 << variable_count, dtype=np.uint64)
  shifts = np.arange(variable_count, dtype=np.uint64)
  bits = ((words[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  features = qubo_features(bits)
  valid_rows, groups = relation(decoded)
  if len(groups) != 22:
    raise ValueError(f"decoder exposes {len(groups)} inverse semantics, expected 22")

  import gurobipy as gp
  env = gp.Env(empty=True)
  env.setParam("OutputFlag", 0)
  env.setParam("Threads", args.threads)
  env.start()
  started = time.monotonic()
  try:
    status, coefficients, rounds, seconds = solve_pair(
      env, features, valid_rows, groups, 2,
      args.relaxation_timeout, args.integer_timeout,
      4, 0.5, 2048, args.seed, False,
    )
    polish = None
    if status == "sat":
      coefficients, polish = polish_coefficients(
        env, features, valid_rows, groups, coefficients,
        2, args.polish_timeout, args.seed,
      )
      if not verify(features, valid_rows, groups, coefficients):
        raise AssertionError("emitted certificate failed exhaustive verification")
  finally:
    env.dispose()
  payload = {
    "format": "cryptoqubo.p23-digit-coordinate-probe.v1",
    "modulus": MODULUS,
    "target": 1,
    "encoding": args.encoding,
    **metadata,
    "variables_per_operand": width,
    "total_variables": variable_count,
    "raw_words_per_operand": len(decoded),
    "legal_words_per_operand": int(np.count_nonzero(decoded >= 0)),
    "semantic_fibers": len(groups),
    "valid_raw_rows": len(valid_rows),
    "singleton_fibers": sum(len(group) == 1 for group in groups),
    "maximum_fiber_size": max(map(len, groups)),
    "status": status,
    "rounds": rounds,
    "solver_seconds": seconds,
    "elapsed_seconds": time.monotonic() - started,
    "coefficients": list(map(int, coefficients)) if coefficients is not None else [],
    "max_abs_coefficient": max(map(abs, coefficients), default=None) if coefficients is not None else None,
    "nonzero_coefficients": sum(value != 0 for value in coefficients) if coefficients is not None else None,
    "coefficient_l1": sum(map(abs, coefficients)) if coefficients is not None else None,
    "polish": polish,
    "decoder": list(map(int, decoded)),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "encoding", "total_variables", "valid_raw_rows", "status",
    "max_abs_coefficient", "nonzero_coefficients", "elapsed_seconds",
  )}, indent=2))


if __name__ == "__main__":
  main()

#!/usr/bin/env python3
"""Search exact fixed-modular leaf QUBOs using quotient coordinates.

The candidate witness contains the bounded binary quotient
``(x*y-target)//modulus`` plus an optional list of exposed cross-products.
Unlike the catalog radix search, the operand coordinates stay canonical.  A
successful family with O(k) correction products would turn the direct CRT
coordinate construction into an O(n)-variable fixed-product QUBO.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict
import itertools
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo


def _bounded_unsigned_weights(maximum: int) -> tuple[int, ...]:
  maximum = int(maximum)
  if maximum < 0:
    raise ValueError("bounded word maximum must be nonnegative")
  if maximum == 0:
    return ()
  width = maximum.bit_length()
  prefix = tuple(1 << bit for bit in range(width - 1))
  return prefix + (maximum - sum(prefix),)


def _encode_bounded(value: int, weights: tuple[int, ...]) -> tuple[int, ...]:
  if not weights:
    if value:
      raise ValueError("a zero-width word cannot encode a nonzero value")
    return ()
  prefix = sum(weights[:-1])
  final = int(value > prefix)
  remainder = value - final * weights[-1]
  result = tuple(
    (remainder >> bit) & 1 for bit in range(len(weights) - 1)
  ) + (final,)
  if sum(bit * weight for bit, weight in zip(result, weights)) != value:
    raise AssertionError("bounded encoder failed")
  return result


def _parse_products(value: str, width: int) -> tuple[tuple[int, int], ...]:
  if not value.strip():
    return ()
  products = []
  for item in value.split(","):
    first, second = item.split(":", 1)
    pair = int(first), int(second)
    if not all(0 <= index < width for index in pair):
      raise ValueError(f"cross-product {item!r} is outside width {width}")
    if pair not in products:
      products.append(pair)
  return tuple(products)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--primitive-root", type=int)
  parser.add_argument("--exponent-offset", type=int, default=0)
  parser.add_argument("--scale", type=int, default=2)
  parser.add_argument(
    "--exponent-code",
    choices=("binary", "gray", "folded", "folded-gray"),
    default="binary",
  )
  parser.add_argument(
    "--exponent-bits",
    help="comma-separated exponent-bit positions (default: every bit)",
  )
  parser.add_argument(
    "--exponent-linear-masks",
    help="comma-separated integer masks whose exponent parities form the code",
  )
  parser.add_argument(
    "--witness",
    choices=("quotient", "exponent", "both", "scaled"),
    default="quotient",
    help="algebraic O(k) witness family",
  )
  parser.add_argument(
    "--products",
    default="",
    help="comma-separated left:right bit-index pairs",
  )
  parser.add_argument("--time-limit", type=float, default=300.0)
  parser.add_argument("--maximum-iterations", type=int, default=3000)
  parser.add_argument("--cut-batch-size", type=int, default=4096)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--eager", action="store_true")
  parser.add_argument(
    "--canonical-binary",
    action="store_true",
    help="use unique binary residues and reject raw values >= modulus",
  )
  parser.add_argument(
    "--ignore-out-of-range",
    action="store_true",
    help="leave raw residues >= modulus to a separate range constraint",
  )
  parser.add_argument(
    "--canonical-quotient",
    action="store_true",
    help="encode the quotient uniquely with ordinary binary weights",
  )
  parser.add_argument("--output", type=Path)
  parser.add_argument("--summary-only", action="store_true")
  args = parser.parse_args()

  modulus = int(args.modulus)
  if modulus < 2:
    raise ValueError("modulus must be at least two")
  target = int(args.target) % modulus
  if args.witness in ("exponent", "both") and target == 0:
    raise ValueError("exponent witnesses require a nonzero target")
  residue_weights = (
    tuple(1 << bit for bit in range((modulus - 1).bit_length()))
    if args.canonical_binary
    else _bounded_unsigned_weights(modulus - 1)
  )
  arithmetic_quotient_weights = (
    tuple(1 << bit for bit in range(max(0, modulus - 2).bit_length()))
    if args.canonical_quotient
    else _bounded_unsigned_weights(max(0, modulus - 2))
  )
  folded_exponent = args.exponent_code.startswith("folded")
  gray_exponent = args.exponent_code.endswith("gray")
  exponent_maximum = (
    (modulus - 1) // 2 if folded_exponent else modulus - 2
  )
  exponent_width = exponent_maximum.bit_length()
  exponent_linear_masks = (
    None if args.exponent_linear_masks is None else tuple(dict.fromkeys(
      int(item, 0) for item in args.exponent_linear_masks.split(",")
      if item.strip()
    ))
  )
  if exponent_linear_masks is not None and args.exponent_bits is not None:
    raise ValueError("choose exponent bits or linear masks, not both")
  if exponent_linear_masks is not None:
    if any(mask <= 0 or mask >= 1 << exponent_width
           for mask in exponent_linear_masks):
      raise ValueError("exponent linear masks exceed the exponent width")
    exponent_positions = ()
  elif args.exponent_bits is None:
    exponent_positions = tuple(range(exponent_width))
  else:
    exponent_positions = tuple(dict.fromkeys(
      int(item) for item in args.exponent_bits.split(",") if item.strip()
    ))
    if any(not 0 <= bit < exponent_width for bit in exponent_positions):
      raise ValueError(
        f"exponent bits must lie between zero and {exponent_width - 1}"
  )
  exponent_weights = tuple(
    1 << bit for bit in range(len(exponent_linear_masks))
  ) if exponent_linear_masks is not None else tuple(
    1 << bit for bit in exponent_positions
  )
  width = len(residue_weights)
  scaled_weights = tuple(1 << bit for bit in range(width))
  witness_weights = (
    arithmetic_quotient_weights if args.witness == "quotient" else
    exponent_weights if args.witness == "exponent" else
    arithmetic_quotient_weights + exponent_weights
    if args.witness == "both" else
    arithmetic_quotient_weights + scaled_weights
  )
  products = _parse_products(args.products, width)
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
  care_mask = tuple(
    first < modulus and second < modulus
    for row in rows for first, second in (values(row),)
  )
  quotient_columns = [[] for _ in witness_weights]
  product_columns = [[] for _ in products]
  logarithms = None
  if args.witness in ("exponent", "both"):
    factors = []
    value = modulus - 1
    divisor = 2
    while divisor * divisor <= value:
      if value % divisor == 0:
        factors.append(divisor)
        while value % divisor == 0:
          value //= divisor
      divisor += 1
    if value > 1:
      factors.append(value)
    roots = tuple(
      candidate for candidate in range(2, modulus)
      if all(pow(candidate, (modulus - 1) // factor, modulus) != 1
             for factor in factors)
    )
    root = roots[0] if args.primitive_root is None else int(args.primitive_root)
    if root not in roots:
      raise ValueError(f"{root} is not a primitive root modulo {modulus}")
    logarithms = {pow(root, exponent, modulus): exponent
                  for exponent in range(modulus - 1)}
  for row in rows:
    first, second = values(row)
    witness_bits = ()
    if args.witness in ("quotient", "both", "scaled"):
      witness_value = min(
        max(0, (first * second - target) // modulus),
        max(0, modulus - 2),
      )
      witness_bits += _encode_bounded(
        witness_value, arithmetic_quotient_weights
      )
    if args.witness in ("exponent", "both"):
      witness_value = logarithms.get(first, 0)
      witness_value = (
        witness_value + int(args.exponent_offset)
      ) % (modulus - 1)
      if folded_exponent:
        witness_value = min(witness_value, modulus - 1 - witness_value)
      if gray_exponent:
        witness_value ^= witness_value >> 1
      witness_bits += (
        tuple((witness_value & mask).bit_count() & 1
              for mask in exponent_linear_masks)
        if exponent_linear_masks is not None else
        tuple((witness_value >> bit) & 1 for bit in exponent_positions)
      )
    if args.witness == "scaled":
      witness_value = (int(args.scale) * first) % modulus
      witness_bits += tuple(
        (witness_value >> bit) & 1 for bit in range(width)
      )
    for column, bit in zip(quotient_columns, witness_bits):
      column.append(bit)
    for column, (left, right) in zip(product_columns, products):
      column.append(row[left] * row[width + right])

  result = synthesize_fixed_witness_qubo(
    predicate,
    input_count,
    tuple(quotient_columns) + tuple(product_columns),
    time_limit=args.time_limit,
    maximum_iterations=args.maximum_iterations,
    cut_batch_size=args.cut_batch_size,
    eager_constraints=args.eager,
    minimize_l1=True,
    care_mask=care_mask if args.ignore_out_of_range else None,
    threads=args.threads,
  )
  payload = {
    "format": "cryptoqubo.modular-quotient-leaf.v1",
    "modulus": modulus,
    "target": target,
    "residue_weights": residue_weights,
    "quotient_weights": arithmetic_quotient_weights,
    "exponent_weights": exponent_weights,
    "exponent_positions": exponent_positions,
    "exponent_linear_masks": exponent_linear_masks,
    "witness": args.witness,
    "primitive_root": root if args.witness in ("exponent", "both") else None,
    "exponent_offset": int(args.exponent_offset) % (modulus - 1),
    "scale": int(args.scale) % modulus,
    "exponent_code": args.exponent_code,
    "correction_products": products,
    "canonical_binary": bool(args.canonical_binary),
    "out_of_range_is_dont_care": bool(args.ignore_out_of_range),
    "canonical_quotient": bool(args.canonical_quotient),
    "input_variables": input_count,
    "auxiliary_variables": len(witness_weights) + len(products),
    "result": {
      key: value
      for key, value in asdict(result).items()
      if key != "auxiliary_truth_columns"
    },
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_suffix(args.output.suffix + ".tmp")
    temporary.write_text(rendered, encoding="utf-8")
    temporary.replace(args.output)
  if args.summary_only:
    print(json.dumps({
      "modulus": modulus,
      "target": target,
      "witness": args.witness,
      "primitive_root": root if args.witness in ("exponent", "both") else None,
      "correction_products": products,
      "auxiliaries": len(witness_weights) + len(products),
      "status": result.status,
      "iterations": result.iterations,
      "cuts": result.cuts,
      "seconds": result.elapsed,
    }), flush=True)
  else:
    print(rendered, end="", flush=True)


if __name__ == "__main__":
  main()

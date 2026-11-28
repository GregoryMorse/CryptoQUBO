#!/usr/bin/env python3
"""Exhaust affine/signed Boolean quotient radices against modular trades.

A Boolean signed-weight word ``offset + sum(w_i b_i)`` is affinely equivalent
to positive absolute weights: complement every bit whose weight is negative
and adjust the offset.  Consequently the exact signed/affine family consists
of sorted positive bases whose subset sums contain a translated consecutive
interval covering every quotient.

For an interval of ``L`` required values, every absolute weight is at most
``L - 1``.  Otherwise the 64 masks split into pairs separated by more than the
interval span, at most one mask from each pair can lie inside it, and six bits
could cover at most 32 of the 46 required values.  This makes the modulus-47,
six-bit enumeration finite and exhaustive.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.analyze_modular_trade_radices import modular_trade_problem
from scripts.analyze_modular_trade_radices import representations
from scripts.analyze_modular_trade_radices import trade_coloring


def _interval_starts(subset_sums: int, length: int) -> tuple[int, ...]:
  """Return starts of all-ones runs of exactly the requested minimum length."""

  if length != 46:
    run = subset_sums
    for shift in range(1, length):
      run &= subset_sums >> shift
    return tuple(index for index in range(run.bit_length()) if (run >> index) & 1)
  run2 = subset_sums & (subset_sums >> 1)
  run4 = run2 & (run2 >> 2)
  run8 = run4 & (run4 >> 4)
  run16 = run8 & (run8 >> 8)
  run32 = run16 & (run16 >> 16)
  run46 = run32 & (run8 >> 32) & (run4 >> 40) & (run2 >> 44)
  return tuple(
    index for index in range(run46.bit_length()) if (run46 >> index) & 1
  )


def affine_bases(width: int, interval_length: int):
  """Yield every positive absolute basis and covered interval translation."""

  maximum_weight = interval_length - 1

  def visit(
    prefix: tuple[int, ...], minimum: int, subset_sums: int, total: int
  ):
    if len(prefix) == width:
      if total < interval_length - 1:
        return
      for start in _interval_starts(subset_sums, interval_length):
        yield prefix, start
      return
    remaining = width - len(prefix)
    if total + remaining * maximum_weight < interval_length - 1:
      return
    for weight in range(minimum, maximum_weight + 1):
      yield from visit(
        prefix + (weight,), weight,
        subset_sums | (subset_sums << weight), total + weight,
      )

  yield from visit((), 1, 1, 0)


def analyze(modulus: int, radix_width: int, maximum_state_bits: int) -> dict:
  valid_rows, quotient, pairs, trades = modular_trade_problem(modulus)
  interval_length = modulus - 1
  records = []
  first_witnesses = {}
  basis_count = 0
  for basis, offset in affine_bases(radix_width, interval_length):
    basis_count += 1
    minimum = None
    for state_bits in range(maximum_state_bits + 1):
      witness = trade_coloring(
        basis, valid_rows, quotient, trades, state_bits,
        subset_offset=offset,
      )
      if witness is None:
        continue
      minimum = state_bits
      enriched = tuple(
        {
          **item,
          "x": pairs[item["semantic_row"]][0],
          "y": pairs[item["semantic_row"]][1],
        }
        for item in witness["representations"]
      )
      first_witnesses.setdefault(str(state_bits), {
        "basis": basis,
        "subset_offset": offset,
        "affine_offset": -offset,
        "representations": enriched,
      })
      break
    records.append({
      "basis": basis,
      "subset_offset": offset,
      "affine_offset": -offset,
      "minimum_trade_state_bits": minimum,
      "total_quotient_representations": sum(
        len(representations(value + offset, basis))
        for value in range(interval_length)
      ),
    })
  histogram = {
    str(state_bits): sum(
      record["minimum_trade_state_bits"] == state_bits for record in records
    )
    for state_bits in range(maximum_state_bits + 1)
  }
  histogram["unresolved"] = sum(
    record["minimum_trade_state_bits"] is None for record in records
  )
  return {
    "format": "cryptoqubo.modular-trade-affine-radix-evasion.v1",
    "modulus": modulus,
    "radix_width": radix_width,
    "interval_length": interval_length,
    "maximum_absolute_weight": interval_length - 1,
    "affine_basis_interval_count": basis_count,
    "trade_count": len(trades),
    "state_width_histogram": histogram,
    "records": records,
    "first_witnesses": first_witnesses,
    "scope": (
      "Exact for all six-coordinate Boolean signed/affine integer quotient "
      "radices after sign-complement normalization to positive absolute "
      "weights and a translated consecutive quotient interval. Ternary "
      "digits are not six Boolean coordinates and are outside this family."
    ),
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--radix-width", type=int)
  parser.add_argument("--maximum-state-bits", type=int, default=0)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  width = (
    (args.modulus - 1).bit_length()
    if args.radix_width is None else int(args.radix_width)
  )
  result = analyze(args.modulus, width, int(args.maximum_state_bits))
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()

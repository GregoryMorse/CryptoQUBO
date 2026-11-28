#!/usr/bin/env python3
"""Generate LaTeX table rows and certified scalars for the RSA paper."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def _atomic_write(path: Path, contents: str) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(contents, encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--profile", type=Path, required=True)
  parser.add_argument("--leaf-frontier", type=Path, required=True)
  parser.add_argument("--square-profile", type=Path, required=True)
  parser.add_argument(
    "--multiplication-benchmarks", type=Path, nargs="*", default=[]
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  profile = json.loads(args.profile.read_text(encoding="utf-8"))
  frontier = json.loads(args.leaf_frontier.read_text(encoding="utf-8"))
  square_profile = json.loads(
    args.square_profile.read_text(encoding="utf-8")
  )
  multiplication_records = []
  for benchmark in args.multiplication_benchmarks:
    multiplication_records.extend(
      json.loads(benchmark.read_text(encoding="utf-8"))
    )
  rows = profile["coordinate_projection"]
  p23 = next(
    item for item in frontier["relations"]
    if int(item["modulus"]) == 23 and int(item["target"]) == 1
  )
  if p23["exact_global_minimum"] != 4:
    raise ValueError("the imported p=23 frontier is not an exact maxQ=4 proof")

  table_rows = []
  carry_word_rows = []
  for row in rows:
    table_rows.append(
      f"{int(row['total_product_bits']):,} & {int(row['primes']):,} & "
      f"{int(row['maximum_prime']):,} & "
      f"{int(row['ordinary_total_variables']):,} & "
      f"{int(row['conditional_compact_total_variables']):,}\\\\"
    )
    carry_word_rows.append(
      f"{int(row['total_product_bits']):,} & "
      f"{int(row['binary_carry_variables']):,} & "
      f"{int(row['ordinary_binary_carry_total_variables']):,} & "
      f"{int(row['conditional_compact_binary_carry_total_variables']):,} & "
      f"{int(row['binary_carry_coefficient_bits_upper_bound']):,} & "
      f"{int(row['binary_carry_quadratic_terms_upper_bound']):,}\\\\"
    )
  square_rows = []
  for row in square_profile:
    if row.get("method") != "crt_square_catalog":
      raise ValueError("square profile contains a non-catalog method")
    if row.get("status") != "ok" or not row.get("witness_verified"):
      raise ValueError("square profile contains an unverified result")
    if int(row["bits"]) not in {16, 32, 40, 64, 128, 256}:
      continue
    square_rows.append(
      f"{int(row['bits']):,} & {int(row['variables']):,} & "
      f"{int(row['quadratic_terms']):,} & "
      f"{abs(int(row['max_abs_coefficient'])).bit_length():,} & "
      f"{int(row['peak_rss_bytes']) / (1 << 20):,.1f}\\\\"
    )
  rectangular_rows = []
  for row in profile["rectangular_carry_projection"]:
    rectangular_rows.append(
      f"{int(row['block_width']):,} & "
      f"{int(row['blocks_per_equality']):,} & "
      f"{int(row['carry_variables']):,} & "
      f"{int(row['coefficient_bits_upper_bound']):,} & "
      f"{int(row['quadratic_terms_upper_bound']):,}\\\\"
    )
  signed_digit_rows = []
  for row in profile["coordinate_signed_digit_projection"]:
    binary = row["binary"]
    naf = row["naf"]
    signed_digit_rows.append(
      f"{int(row['total_product_bits']):,} & "
      f"{100 * float(row['digit_reduction_fraction']):.1f}\\% & "
      f"{int(binary['maximum_total_column_height']):,}/"
      f"{int(naf['maximum_total_column_height']):,} & "
      f"{int(binary['maximum_carry_span']):,}/"
      f"{int(naf['maximum_carry_span']):,} & "
      f"{int(binary['coefficient_bits_upper_bound']):,}/"
      f"{int(naf['coefficient_bits_upper_bound']):,}\\\\"
    )
  benchmark_rows = []
  method_order = (
    ("gradeschool", "grade school"),
    ("karatsuba", "Karatsuba"),
    ("toom2", "Toom-2"),
    ("toom3_gmp", "Toom-3 GMP"),
    ("toom3_cook", "Toom-3 Cook"),
    ("toom4", "Toom-4 balanced"),
    ("toom4_cook", "Toom-4 Cook"),
    ("crt", "catalog CRT"),
  )
  by_key = {
    (int(row["bits"]), row["method"]): row
    for row in multiplication_records
  }
  if multiplication_records:
    for bits in (64, 128, 256):
      for method, _label in method_order:
        row = by_key.get((bits, method))
        if row is None or row.get("status") != "ok":
          raise ValueError(f"missing successful {bits}-bit {method} benchmark")
        if not row.get("witness_verified"):
          raise ValueError(f"unverified {bits}-bit {method} benchmark")
    for method, label in method_order:
      rows_for_method = [by_key[(bits, method)] for bits in (64, 128, 256)]
      largest = rows_for_method[-1]
      benchmark_rows.append(
        f"{label} & "
        + " & ".join(f"{int(row['variables']):,}" for row in rows_for_method)
        + f" & {int(largest['quadratic_terms']):,} & "
        + f"{abs(int(largest['max_abs_coefficient'])).bit_length():,}\\\\"
      )
  contents = [
    "% Generated by scripts/generate_rsa_paper_results.py; do not edit.",
    "\\newcommand{\\CrtCoordinateRows}{%",
    *[f"  {row}" for row in table_rows],
    "}",
    "\\newcommand{\\CarryWordRows}{%",
    *[f"  {row}" for row in carry_word_rows],
    "}",
    "\\newcommand{\\RectangularCarryRows}{%",
    *[f"  {row}" for row in rectangular_rows],
    "}",
    "\\newcommand{\\SignedDigitRows}{%",
    *[f"  {row}" for row in signed_digit_rows],
    "}",
    "\\newcommand{\\CrtSquareCatalogRows}{%",
    *[f"  {row}" for row in square_rows],
    "}",
    "\\newcommand{\\MultiplicationBenchmarkRows}{%",
    *[f"  {row}" for row in benchmark_rows],
    "}",
    "\\newcommand{\\PtwentythreeOptimalMaxQ}{4}",
    "\\newcommand{\\PtwentythreeBasisLeft}{(1,2,4,6,10)}",
    "\\newcommand{\\PtwentythreeBasisRight}{(1,2,4,8,8)}",
  ]
  _atomic_write(args.output, "\n".join(contents) + "\n")


if __name__ == "__main__":
  main()

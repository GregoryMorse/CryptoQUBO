#!/usr/bin/env python3
"""Generate a compact catalog of constructive arithmetic QUBO tiles."""

from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.arithmetic_relation_tiles import (
  bounded_seven_term_product_counter_tile,
  coefficient_four_signed_seven_term_product_counter_tile,
  coefficient_six_signed_seven_product_counter_tile,
  global_unsigned_multiplication_tile,
  global_unsigned_square_tile,
  multi_product_counter_tile,
  modular_population_counter_tile,
  population_counter_tile,
  product_population_counter_tile,
  unit_product_balance_tile,
  weighted_column_compressor_tile,
  windowed_unsigned_multiplication_tile,
  windowed_unsigned_square_tile,
)
from compiler.multiplication_qubo import (
  schoolbook_multiplication_qubo,
  three_by_three_four_aux_qubo,
  three_by_four_composed_qubo,
  three_by_four_eight_aux_qubo,
  three_by_four_seven_aux_qubo,
  two_by_four_three_aux_qubo,
  two_by_three_two_aux_qubo,
  two_by_five_five_aux_qubo,
  two_by_k_direct_qubo_coefficients,
)
from compiler.diagonal_multiplication_qubo import (
  diagonal_multiplication_transition_tile,
)
from compiler.multiplication_window_qubo import (
  low_three_column_multiplication_tile,
  low_three_column_streaming_tile,
  low_three_column_state_exposing_tile,
  low_two_column_multiplication_tile,
  make_multiplication_window_relation,
  multiplication_window_product_balance_tile,
)
from compiler.product_sum_qubo import product_sum_qubo


@dataclass(frozen=True)
class CatalogRow:
  family: str
  instance: str
  semantic_variables: int
  output_variables: int
  auxiliaries: int
  baseline_auxiliaries: int | None
  maximum_absolute_coefficient: int
  nonzero_coefficients: int
  equation: str
  certificate: str


def _tile_row(family, instance, tile, baseline, certificate):
  coefficients = (
    (tile.qubo.offset,)
    + tile.qubo.linear
    + tuple(value for _first, _second, value in tile.qubo.quadratic)
  )
  return CatalogRow(
    family,
    instance,
    tile.qubo.semantic_variables,
    len(tile.output_names),
    tile.local_auxiliaries,
    baseline,
    tile.maximum_absolute_coefficient,
    sum(value != 0 for value in coefficients),
    " AND ".join(tile.equations),
    certificate,
  )


def build_catalog() -> tuple[CatalogRow, ...]:
  rows = []
  for fanin in range(2, 33):
    tile = population_counter_tile(fanin)
    rows.append(_tile_row(
      "population-counter",
      f"{fanin}:{fanin.bit_length()}",
      tile,
      None,
      "one exact integer-equality square",
    ))
  for counts in ((3,), (5,), (7,), (3, 2), (4, 4, 2), (8, 4, 2, 1)):
    tile = weighted_column_compressor_tile(counts)
    rows.append(_tile_row(
      "weighted-compressor",
      ":".join(map(str, counts)),
      tile,
      None,
      "one exact weighted-equality square",
    ))
  for addends in range(33):
    tile = product_population_counter_tile(addends)
    rows.append(_tile_row(
      "product-counter",
      f"1-product+{addends}-bits",
      tile,
      1,
      "unit-product balance fused with a population counter",
    ))
  for products in range(2, 17):
    for addends in (0, 2, 4):
      tile = multi_product_counter_tile(products, addends)
      rows.append(_tile_row(
        "multi-product-counter",
        f"{products}-products+{addends}-bits",
        tile,
        products,
        "all but one product witnessed; final product absorbed",
      ))
  for products in range(1, 8):
    tile = bounded_seven_term_product_counter_tile(products)
    rows.append(_tile_row(
      "bounded-product-counter",
      f"{products}-products+{7 - products}-bits",
      tile,
      products,
      "joint exact max-Q-four core; all but one product witnessed",
    ))
  for instance, tile, baseline, certificate in (
    (
      "1-negative-product+6-positive-products",
      coefficient_six_signed_seven_product_counter_tile(),
      7,
      "biased signed count; exact max-Q-four core plus six AND witnesses",
    ),
    (
      "1-product+1-complemented-bit+5-bits",
      coefficient_four_signed_seven_term_product_counter_tile(),
      1,
      "exact signed minimax lift; max-Q four; optimal sparsity at that bound",
    ),
  ):
    rows.append(_tile_row(
      "bounded-product-counter",
      instance,
      tile,
      baseline,
      certificate,
    ))
  for fanin, modulus in ((5, 3), (8, 3), (8, 5), (12, 5)):
    tile = modular_population_counter_tile(fanin, modulus)
    rows.append(_tile_row(
      "modular-counter",
      f"{fanin}-mod-{modulus}",
      tile,
      None,
      "balance square plus one-hot residue square",
    ))
  selector = unit_product_balance_tile({
    "z0": 1,
    "y0": -1,
    "y1": -2,
  })
  rows.append(_tile_row(
    "unit-product-balance",
    "L+c*d=0",
    selector,
    1,
    "integer factorization of 2L^2+(2c+2d-1)L+cd",
  ))

  for terms in range(1, 17):
    encoding = product_sum_qubo(terms)
    rows.append(CatalogRow(
      "product-sum",
      f"{terms}-products",
      encoding.semantic_count,
      encoding.output_bits,
      encoding.auxiliary_count,
      terms,
      max(map(abs, encoding.coefficients), default=0),
      sum(value != 0 for value in encoding.coefficients),
      "sum(a_i*b_i) = binary Y",
      (
        "constructive unit-product selector; trade-clique lower bound"
        if terms in (4, 5, 6)
        else "constructive unit-product selector"
      ),
    ))

  for terms in range(1, 5):
    transition = diagonal_multiplication_transition_tile(terms)
    rows.append(_tile_row(
      "diagonal-transition",
      f"{terms}-products",
      transition,
      terms,
      "exact finite carry transition; exhaustive projected-zero certificate",
    ))

  for width in range(2, 33):
    improved = {
      3: two_by_three_two_aux_qubo,
      4: two_by_four_three_aux_qubo,
      5: two_by_five_five_aux_qubo,
    }.get(width)
    improved = None if improved is None else improved()
    coefficients = (
      improved.coefficients
      if improved is not None
      else two_by_k_direct_qubo_coefficients(width)
    )
    rows.append(CatalogRow(
      "multiplication-tile",
      f"2x{width}",
      2 * (width + 2),
      width + 2,
      improved.nsubs if improved is not None else 2 * width - 3,
      2 * width - 1,
      max(map(abs, coefficients), default=0),
      sum(value != 0 for value in coefficients),
      "unsigned 2-by-k multiplication",
      (
        f"exhaustive 2^{improved.n + improved.nsubs}-row "
        "SAT/Farkas learned-codebook certificate"
        if improved is not None
        else "width-independent four-state telescoping carry certificate"
      ),
    ))

  sparse = three_by_three_four_aux_qubo()
  schoolbook = schoolbook_multiplication_qubo(3, 3)
  rows.append(CatalogRow(
    "multiplication-tile",
    "3x3",
    sparse.n,
    6,
    sparse.nsubs,
    schoolbook.nsubs,
    max(map(abs, sparse.coefficients), default=0),
    sum(value != 0 for value in sparse.coefficients),
    "unsigned 3-by-3 multiplication",
    "exhaustive 2^16-row learned-codebook certificate",
  ))
  composed = three_by_four_seven_aux_qubo()
  schoolbook_3x4 = schoolbook_multiplication_qubo(3, 4)
  rows.append(CatalogRow(
    "multiplication-tile",
    "3x4",
    composed.n,
    7,
    composed.nsubs,
    schoolbook_3x4.nsubs,
    max(map(abs, composed.coefficients), default=0),
    sum(value != 0 for value in composed.coefficients),
    "unsigned 3-by-4 multiplication",
    "exact nonlinear quotient of the learned-core extension",
  ))
  low_corner = low_two_column_multiplication_tile()
  rows.append(_tile_row(
    "multiplication-window",
    "low-two-columns",
    low_corner,
    2,
    "exact exhaustive 2^8-row mined macro certificate",
  ))
  low_three = low_three_column_multiplication_tile()
  rows.append(_tile_row(
    "multiplication-window",
    "low-three-columns-3x3-corner",
    low_three,
    5,
    "exact exhaustive 2^15-row mined macro certificate",
  ))
  low_three_stream = low_three_column_streaming_tile()
  rows.append(_tile_row(
    "multiplication-stream",
    "low-three-product-bits",
    low_three_stream,
    6,
    "rank-five GF(2) quotient of the exact six-state mined stream",
  ))
  low_three_interface = low_three_column_state_exposing_tile()
  rows.append(_tile_row(
    "multiplication-stream-interface",
    "low-three-product-bits+five-state",
    low_three_interface,
    None,
    "same kernel-011101 certificate with state typed as composable outputs",
  ))
  diagonal_two = multiplication_window_product_balance_tile(
    make_multiplication_window_relation(
      4, 5, 3, 5, carry_in_bits=2, carry_out_bits=2
    )
  )
  rows.append(_tile_row(
    "multiplication-window",
    "two-full-m4-diagonals",
    diagonal_two,
    8,
    "solver-free whole-window weighted balance; one of eight products absorbed",
  ))

  for width in (3, 4, 5, 6):
    global_multiplier = global_unsigned_multiplication_tile(width, width)
    windowed_multiplier = windowed_unsigned_multiplication_tile(width, width)
    rows.append(_tile_row(
      "arithmetic-circuit-multiplier",
      f"{width}x{width}-global",
      global_multiplier,
      width * width - 1,
      "divided global product balance; solver-free algebraic certificate",
    ))
    rows.append(_tile_row(
      "arithmetic-circuit-multiplier",
      f"{width}x{width}-windowed",
      windowed_multiplier,
      width * width - 1,
      "weighted column windows with an exact shared carry circuit",
    ))
  rectangular = windowed_unsigned_multiplication_tile(3, 4)
  rows.append(_tile_row(
    "arithmetic-circuit-multiplier",
    "3x4-windowed",
    rectangular,
    11,
    "weighted column windows with an exact shared carry circuit",
  ))

  for width in range(2, 9):
    global_square = global_unsigned_square_tile(width)
    windowed_square = windowed_unsigned_square_tile(width)
    baseline = width * (width - 1) // 2
    rows.append(_tile_row(
      "arithmetic-circuit-square",
      f"{width}-bit-global",
      global_square,
      baseline,
      "divided global square balance; solver-free algebraic certificate",
    ))
    rows.append(_tile_row(
      "arithmetic-circuit-square",
      f"{width}-bit-windowed",
      windowed_square,
      baseline,
      "weighted column windows with exact shared carry wires",
    ))
  return tuple(rows)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument(
    "--directory",
    type=Path,
    default=Path("research_results/arithmetic_relation_tiles"),
  )
  args = parser.parse_args()
  args.directory.mkdir(parents=True, exist_ok=True)
  rows = build_catalog()
  payload = {
    "format": "cryptoqubo.arithmetic-relation-tile-catalog",
    "priority": [
      "auxiliaries",
      "maximum_absolute_coefficient",
      "nonzero_coefficients",
    ],
    "rows": [asdict(row) for row in rows],
  }
  json_path = args.directory / "catalog.json"
  json_path.write_text(
    json.dumps(payload, indent=2) + "\n", encoding="utf-8"
  )

  selected = [
    row for row in rows
    if (
      row.family == "unit-product-balance"
      or row.family == "multiplication-tile"
      and row.instance in {
        "2x2", "2x3", "2x4", "2x5", "2x8", "2x16", "2x32",
        "3x3", "3x4",
      }
      or row.family == "population-counter"
      and row.instance in {"3:2", "5:3", "7:3", "15:4", "31:5"}
      or row.family == "weighted-compressor"
      or row.family == "product-counter"
      and row.instance in {
        "1-product+0-bits",
        "1-product+2-bits",
        "1-product+4-bits",
        "1-product+6-bits",
        "1-product+8-bits",
        "1-product+16-bits",
        "1-product+32-bits",
      }
      or row.family == "multi-product-counter"
      and row.instance in {
        "2-products+2-bits",
        "4-products+2-bits",
        "7-products+0-bits",
        "8-products+2-bits",
        "16-products+2-bits",
      }
      or row.family == "bounded-product-counter"
      or row.family == "modular-counter"
      or row.family == "product-sum"
      and row.instance in {"2-products", "4-products", "6-products", "8-products", "16-products"}
      or row.family == "arithmetic-circuit-multiplier"
      and row.instance in {
        "3x3-windowed",
        "3x4-windowed",
        "4x4-global",
        "4x4-windowed",
      }
      or row.family == "multiplication-window"
      or row.family == "diagonal-transition"
      or row.family == "multiplication-stream"
      or row.family == "multiplication-stream-interface"
      or row.family == "arithmetic-circuit-square"
      and row.instance in {
        "3-bit-windowed",
        "4-bit-windowed",
        "5-bit-windowed",
        "6-bit-global",
        "6-bit-windowed",
      }
    )
  ]
  lines = [
    "# Arithmetic relation tile catalog",
    "",
    "Every row is a constructive exact nonnegative QUBO. `aux` counts local "
    "quadratization witnesses; output wires are listed separately because "
    "they cost variables only when internal to a larger construction.",
    "",
    "| family | instance | semantic vars | outputs | aux | baseline aux | "
    "max coefficient | nonzero coefficients | certificate |",
    "|:---|:---|---:|---:|---:|---:|---:|---:|:---|",
  ]
  for row in selected:
    baseline = "" if row.baseline_auxiliaries is None else row.baseline_auxiliaries
    lines.append(
      f"| {row.family} | {row.instance} | {row.semantic_variables} | "
      f"{row.output_variables} | {row.auxiliaries} | {baseline} | "
      f"{row.maximum_absolute_coefficient} | "
      f"{row.nonzero_coefficients} | {row.certificate} |"
    )
  markdown_path = args.directory / "catalog.md"
  markdown_path.write_text("\n".join(map(str, lines)) + "\n", encoding="utf-8")
  print(json_path)
  print(markdown_path)


if __name__ == "__main__":
  main()

#!/usr/bin/env python3
"""Calibrate compact square codebooks against schoolbook product witnesses.

For a fixed width, every candidate coordinate is represented by its parity
syndrome on the exact four-row quadratic moment trades.  Minimum set covers of
those trades are only necessary candidates; ``--exact`` sends each minimum
cover through the complete fixed-witness QUBO oracle.
"""

from __future__ import annotations

import argparse
from itertools import combinations
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo
from compiler.trade_qubo import octahedral_trade_hyperedges
from sat_qubo.binary_square import (
  KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS,
  binary_square_auxiliary_columns,
  binary_square_relation_table,
  square_column_trace,
)


def _schoolbook_columns(width: int, table: tuple[bool, ...]):
  output_bits = 2 * width
  result = []
  for first in range(width):
    for second in range(first + 1, width):
      column = tuple(
        int(
          valid
          and (index >> output_bits) >> first & 1
          and (index >> output_bits) >> second & 1
        )
        for index, valid in enumerate(table)
      )
      result.append((f"x{first}*x{second}", column))
  return tuple(result)


def _minimum_trade_covers(candidates, trades):
  signatures = {
    name: tuple(
      sum(column[row] for row in edge) & 1 for edge in trades
    )
    for name, column in candidates
  }
  for size in range(len(candidates) + 1):
    covers = tuple(
      tuple(name for name, _column in selected)
      for selected in combinations(candidates, size)
      if all(
        any(signatures[name][trade] for name, _column in selected)
        for trade in range(len(trades))
      )
    )
    if covers:
      return signatures, covers
  return signatures, ()


def _structural_columns(
    width: int,
    table: tuple[bool, ...],
) -> tuple[tuple[str, tuple[int, ...]], ...]:
  """Return deduplicated product and carry functions on valid squares."""

  size = 1 << width
  output_bits = 2 * width
  candidates: dict[tuple[int, ...], tuple[int, str]] = {}

  def add(name: str, values, priority: int) -> None:
    values = tuple(map(int, values))
    if len(values) != size:
      raise ValueError("structural function has the wrong input width")
    if values[0]:
      values = tuple(1 ^ value for value in values)
      name = f"not({name})"
    if not any(values) or all(values):
      return
    full = tuple(
      int(valid and values[index >> output_bits])
      for index, valid in enumerate(table)
    )
    previous = candidates.get(full)
    if previous is None or (priority, name) < previous:
      candidates[full] = (priority, name)

  xbits = tuple(
    tuple(value >> bit & 1 for value in range(size))
    for bit in range(width)
  )
  ybits = tuple(
    tuple(value * value >> bit & 1 for value in range(size))
    for bit in range(2 * width)
  )
  for first in range(width):
    for second in range(first + 1, width):
      add(
        f"x{first}*x{second}",
        (a & b for a, b in zip(xbits[first], xbits[second])),
        0,
      )
  for xbit in range(width):
    for ybit in range(2 * width):
      add(
        f"x{xbit}*y{ybit}",
        (a & b for a, b in zip(xbits[xbit], ybits[ybit])),
        1,
      )
  for first in range(2 * width):
    for second in range(first + 1, 2 * width):
      add(
        f"y{first}*y{second}",
        (a & b for a, b in zip(ybits[first], ybits[second])),
        3,
      )

  traces = tuple(square_column_trace(value, width) for value in range(size))
  for column in range(2 * width):
    for field in ("cross_products", "carry_in", "total", "carry_out"):
      values = tuple(
        getattr(trace[column], field) for trace in traces
      )
      maximum = max(values)
      for bit in range(maximum.bit_length()):
        add(
          f"{field}[{column}].b{bit}",
          (value >> bit & 1 for value in values),
          2,
        )
      for threshold in range(1, maximum + 1):
        add(
          f"{field}[{column}]>={threshold}",
          (value >= threshold for value in values),
          2,
        )
        add(
          f"{field}[{column}]=={threshold}",
          (value == threshold for value in values),
          2,
        )

  if width in KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS:
    for index, column in enumerate(binary_square_auxiliary_columns(width)):
      previous = candidates.get(column)
      if previous is None or (9, f"known{index}") < previous:
        candidates[column] = (9, f"known{index}")
  return tuple(
    (name, column)
    for column, (priority, name) in sorted(
      candidates.items(), key=lambda item: (*item[1], item[0])
    )
  )


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--width", type=int, default=5)
  parser.add_argument("--exact", action="store_true")
  parser.add_argument("--time-limit", type=float, default=120)
  parser.add_argument(
    "--scan-anchor",
    help="exact-test structural second coordinates beside this candidate",
  )
  parser.add_argument("--scan-limit", type=int)
  parser.add_argument(
    "--additional-count",
    type=int,
    default=1,
    help="number of structural coordinates to add beside the scan anchors",
  )
  parser.add_argument(
    "--only-candidate",
    help="with --scan-anchor, exact-test only this structural candidate",
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  table = binary_square_relation_table(args.width)
  trades = octahedral_trade_hyperedges(table, 3 * args.width)
  schoolbook = _schoolbook_columns(args.width, table)
  known = (
    tuple(
      (f"known{index}", column)
      for index, column in enumerate(
        binary_square_auxiliary_columns(args.width)
      )
    )
    if args.width in KNOWN_BINARY_SQUARE_AUXILIARY_SUPPORTS
    else ()
  )
  candidates = schoolbook + known
  signatures, covers = _minimum_trade_covers(candidates, trades)
  by_name = dict(candidates)
  payload: dict[str, object] = {
    "relation": "unsigned-binary-square",
    "width": args.width,
    "trade_hyperedges": len(trades),
    "schoolbook_products": len(schoolbook),
    "known_auxiliaries": len(known),
    "signatures": {
      name: {
        "bits": signature,
        "weight": sum(signature),
      }
      for name, signature in signatures.items()
    },
    "minimum_trade_cover_size": len(covers[0]) if covers else None,
    "minimum_trade_covers": covers,
  }

  if args.exact:
    exact_results = []
    for cover in covers:
      result = synthesize_fixed_witness_qubo(
        table,
        3 * args.width,
        tuple(by_name[name] for name in cover),
        time_limit=args.time_limit,
        maximum_iterations=2000,
        cut_batch_size=4096,
      )
      record: dict[str, object] = {
        "cover": cover,
        "status": result.status,
        "iterations": result.iterations,
        "cuts": result.cuts,
        "seconds": result.elapsed,
        "message": result.message,
      }
      if result.coefficients is not None:
        record["coefficients"] = result.coefficients
        record["metrics"] = {
          "semantic_variables": 3 * args.width,
          "auxiliary_variables": len(cover),
          "total_variables": 3 * args.width + len(cover),
          "nonzero_coefficients": sum(
            coefficient != 0 for coefficient in result.coefficients
          ),
          "maximum_absolute_coefficient": max(
            map(abs, result.coefficients), default=0
          ),
        }
      exact_results.append(record)
      print(json.dumps({
        "cover": cover,
        "status": result.status,
        "seconds": result.elapsed,
      }), flush=True)
    payload["exact_results"] = exact_results

  if args.scan_anchor is not None:
    structural = _structural_columns(args.width, table)
    structural_by_name = dict(structural)
    anchor_names = tuple(
      name.strip() for name in args.scan_anchor.split(",") if name.strip()
    )
    if not anchor_names:
      raise ValueError("scan anchor list is empty")
    anchor_columns = []
    for anchor_name in anchor_names:
      anchor_column = dict(candidates).get(anchor_name)
      if anchor_column is None:
        anchor_column = structural_by_name.get(anchor_name)
      if anchor_column is None:
        raise ValueError(f"unknown scan anchor {anchor_name!r}")
      anchor_columns.append(anchor_column)
    anchor_signatures = tuple(
      tuple(
        sum(anchor_column[row] for row in edge) & 1 for edge in trades
      )
      for anchor_column in anchor_columns
    )
    available = tuple(
      (name, column) for name, column in structural
      if name not in anchor_names
    )
    if args.additional_count < 1:
      raise ValueError("additional count must be positive")
    if args.only_candidate is not None:
      requested = tuple(
        name.strip() for name in args.only_candidate.split(",")
        if name.strip()
      )
      if len(requested) != args.additional_count:
        raise ValueError(
          "only-candidate count does not match --additional-count"
        )
      available_by_name = dict(available)
      try:
        selections = (tuple(
          (name, available_by_name[name]) for name in requested
        ),)
      except KeyError as error:
        raise ValueError(
          f"unknown structural candidate {error.args[0]!r}"
        ) from error
    else:
      selections = combinations(available, args.additional_count)
    survivors = []
    for selected in selections:
      names = tuple(name for name, _column in selected)
      columns = tuple(column for _name, column in selected)
      signatures = tuple(
        tuple(
          sum(column[row] for row in edge) & 1 for edge in trades
        )
        for column in columns
      )
      if all(
          any(
            anchor_signature[index]
            for anchor_signature in anchor_signatures
          ) or any(signature[index] for signature in signatures)
          for index in range(len(trades))
      ):
        survivors.append((names, columns, signatures))
    if args.only_candidate is not None:
      if not survivors:
        raise ValueError(
          f"candidate {args.only_candidate!r} does not survive the trade filter"
        )
    if args.scan_limit is not None:
      survivors = survivors[:args.scan_limit]
    scan_results = []
    for names, columns, signatures in survivors:
      result = synthesize_fixed_witness_qubo(
        table,
        3 * args.width,
        (*anchor_columns, *columns),
        time_limit=args.time_limit,
        maximum_iterations=2000,
        cut_batch_size=4096,
      )
      record: dict[str, object] = {
        "candidates": names,
        "trade_signatures": signatures,
        "status": result.status,
        "iterations": result.iterations,
        "cuts": result.cuts,
        "seconds": result.elapsed,
        "message": result.message,
      }
      if result.coefficients is not None:
        record["coefficients"] = result.coefficients
        record["metrics"] = {
          "semantic_variables": 3 * args.width,
          "auxiliary_variables": len(anchor_columns) + len(columns),
          "total_variables": (
            3 * args.width + len(anchor_columns) + len(columns)
          ),
          "nonzero_coefficients": sum(
            coefficient != 0 for coefficient in result.coefficients
          ),
          "maximum_absolute_coefficient": max(
            map(abs, result.coefficients), default=0
          ),
        }
      scan_results.append(record)
      print(json.dumps({
        "anchors": anchor_names,
        "candidates": names,
        "status": result.status,
        "seconds": result.elapsed,
      }), flush=True)
    payload["structural_scan"] = {
      "anchors": anchor_names,
      "candidate_bank_size": len(structural),
      "trade_survivors": len(survivors),
      "results": scan_results,
    }

  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is None:
    print(rendered, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
    print(args.output)


if __name__ == "__main__":
  main()

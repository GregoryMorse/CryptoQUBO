#!/usr/bin/env python3
"""Test whether a residual latent codebook can replace earlier dyadic states.

The promoted r=10 residual tile exposes ``e,a0,a1,a2`` from ``x0..x5``.
Those variables need not be mere zero-weight auxiliaries: they may also be
coordinates of the inverse radix.  This program solves the complete modular
decoder while accounting for *every* zero-energy auxiliary label of the tile.
Consequently an accepted result is compositionally sound even when the fixed
witness QUBO has more than one zero label in a valid fiber.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import qubo_features  # noqa: E402
from sat_qubo.modular_qubo import (  # noqa: E402
  solve_power_of_two_modular_linear_system,
)
from scripts.search_dyadic_quotient_module_cells import _compile_case  # noqa: E402


def _energy(coefficients: tuple[int, ...], bits: tuple[int, ...]) -> int:
  return sum(c * f for c, f in zip(coefficients, qubo_features(bits)))


def _local_index(bits: tuple[int, ...]) -> int:
  """Index used by the promoted latent truth masks (x0 is the MSB)."""
  return sum(int(bit) << (len(bits) - 1 - index)
             for index, bit in enumerate(bits))


def _column_from_mask(
    mask: int, input_columns: tuple[int, ...], e_column: int, rows: int,
) -> int:
  result = 0
  for row in range(rows):
    local = tuple((column >> row) & 1 for column in input_columns)
    e = (e_column >> row) & 1
    result |= ((mask >> _local_index((*local, e))) & 1) << row
  return result


def _solve_with_zero_degeneracy(
    exponent: int,
    input_columns: tuple[int, ...],
    deterministic_columns: tuple[int, ...],
    e_column: int,
    auxiliary_columns: tuple[int, ...],
    coefficients: tuple[int, ...],
) -> tuple[int, ...] | None:
  """Solve offset/weights, constraining every tile zero to decode correctly."""
  rows = 1 << (exponent - 1)
  modulus = 1 << exponent
  matrix: list[tuple[int, ...]] = []
  targets: list[int] = []
  zero_labels: dict[tuple[int, ...], tuple[tuple[int, ...], ...]] = {}
  for local in itertools.product((0, 1), repeat=6):
    e = (e_column >> sum(bit << index for index, bit in enumerate(local))) & 1
    labels = []
    for auxiliary in itertools.product((0, 1), repeat=len(auxiliary_columns)):
      if _energy(coefficients, (*local, e, *auxiliary)) == 0:
        labels.append(auxiliary)
    if not labels:
      return None
    zero_labels[local] = tuple(labels)

  for row in range(rows):
    inputs = tuple((column >> row) & 1 for column in input_columns)
    deterministic = tuple(
      (column >> row) & 1 for column in deterministic_columns
    )
    local = inputs[:6]
    e = (e_column >> row) & 1
    target = pow(1 + 2 * row, -1, modulus)
    for auxiliary in zero_labels[local]:
      matrix.append((1, *inputs, *deterministic, e, *auxiliary))
      targets.append(target)
  solved = solve_power_of_two_modular_linear_system(
    tuple(matrix), tuple(targets), modulus,
  )
  return None if solved is None else solved.particular


def analyze(
    seed_path: Path, catalog_path: Path, auxiliary_count: int,
    projection_summaries: tuple[Path, ...] = (),
) -> dict:
  seed = json.loads(seed_path.read_text(encoding="utf-8"))
  catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
  records = [
    record for record in catalog.get("records", ())
    if int(record["auxiliary_count"]) == auxiliary_count
  ]
  for summary_path in projection_summaries:
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    records.extend(
      record for record in summary.get("records", ())
      if int(record["auxiliary_count"]) == auxiliary_count
    )
  if not records:
    records = [catalog["best_by_auxiliary_count"][str(auxiliary_count)]]

  exponent = int(seed["exponent"])
  _source, survivors, _removed, _base, _syndrome, _full = _compile_case(
    exponent, int(seed["removal_count"]), int(seed["removal_index"]),
  )
  inputs = tuple(signal for signal in survivors if signal.kind == "input")
  old_states = tuple(signal for signal in survivors if signal.kind != "input")
  if tuple(signal.name for signal in inputs[:6]) != tuple(f"x{i}" for i in range(6)):
    raise AssertionError("unexpected dyadic input ordering")
  rows = 1 << (exponent - 1)
  input_columns = tuple(signal.column for signal in inputs)
  residual_code = int(catalog["residual_truth_code"])
  e_column = sum(
    ((residual_code >> sum(
      ((input_columns[index] >> row) & 1) << index for index in range(6)
    )) & 1) << row
    for row in range(rows)
  )
  trials = []
  tested_chart_count = 0
  seen_charts: set[tuple[int, ...]] = set()
  for record in records:
    coefficients = tuple(map(int, record.get(
      "coefficient_vector", record.get("coefficients", ()),
    )))
    if not coefficients:
      continue
    masks = tuple(map(int, record["auxiliary_truth_masks"]))
    if len(masks) != auxiliary_count:
      raise AssertionError("catalog auxiliary count mismatch")
    if masks in seen_charts:
      continue
    seen_charts.add(masks)
    tested_chart_count += 1
    auxiliary_columns = tuple(
      _column_from_mask(mask, input_columns[:6], e_column, rows)
      for mask in masks
    )
    for kept in itertools.chain.from_iterable(
        itertools.combinations(old_states, size)
        for size in range(len(old_states) + 1)
    ):
      solved = _solve_with_zero_degeneracy(
        exponent, input_columns, tuple(signal.column for signal in kept),
        e_column, auxiliary_columns, coefficients,
      )
      if solved is None:
        continue
      nonlinear = len(kept) + 1 + auxiliary_count
      trials.append({
        "source": record.get("source"),
        "auxiliary_truth_masks": list(masks),
        "kept_old_state_names": [signal.name for signal in kept],
        "nonlinear_radix_coordinates": nonlinear,
        "total_radix_variables": 2 * (exponent - 1) + nonlinear,
        "decoder_coefficients": list(solved),
      })
  trials.sort(key=lambda item: (
    item["total_radix_variables"], item["kept_old_state_names"],
  ))
  return {
    "format": "cryptoqubo.dyadic-residual-codebook-decoder-reuse.v1",
    "seed": str(seed_path),
    "catalog": str(catalog_path),
    "projection_summaries": [str(path) for path in projection_summaries],
    "exponent": exponent,
    "auxiliary_count": auxiliary_count,
    "old_state_names": [signal.name for signal in old_states],
    "tile_output_count": 1 + auxiliary_count,
    "tested_chart_count": tested_chart_count,
    "feasible_trial_count": len(trials),
    "best": trials[0] if trials else None,
    "trials": trials,
    "verified_zero_degeneracy": True,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--seed", type=Path, required=True)
  parser.add_argument("--catalog", type=Path, required=True)
  parser.add_argument("--auxiliary-count", type=int, default=3)
  parser.add_argument("--projection-summary", type=Path, action="append",
                      default=[])
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = analyze(
    args.seed, args.catalog, args.auxiliary_count,
    tuple(args.projection_summary),
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    "feasible_trial_count": payload["feasible_trial_count"],
    "best": payload["best"],
  }))


if __name__ == "__main__":
  main()

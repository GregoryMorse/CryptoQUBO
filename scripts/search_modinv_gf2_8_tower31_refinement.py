#!/usr/bin/env python3
"""Repair the 31 natural inverse witnesses with one SAT-synthesized bit."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path

from scripts.search_modinv_gf2_8_tower_witnesses import _tower_columns
from compiler.gf2_inversion_qubo import modinv_gf2_8_permutation
from compiler.scalable_permutation_exposure_qubo import (
  synthesize_fixed_permutation_witness_qubo,
  synthesize_one_bit_permutation_refinement,
)


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--time-limit", type=float, default=900)
  parser.add_argument("--global-time-limit", type=float, default=600)
  parser.add_argument("--separator-time-limit", type=float, default=90)
  parser.add_argument("--maximum-iterations", type=int, default=100_000)
  parser.add_argument("--resume", type=Path)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  candidates = _tower_columns(True, True)
  scaffold, seed = candidates[:-1], candidates[-1]
  if len(scaffold) != 31 or seed[0] != "quadratic_trade_anf":
    raise AssertionError("the structured witness family changed")
  inherited_conflicts = ()
  inherited_cuts = ()
  if args.resume is not None:
    payload = json.loads(args.resume.read_text())
    inherited_conflicts = tuple(
      tuple((int(row), int(bit)) for row, bit in conflict)
      for conflict in payload.get("conflicts", ())
    )
    inherited_cuts = tuple(map(int, payload.get("global_cut_rows", ())))

  def progress(item):
    conflicts = int(item["conflicts"])
    if (
      "farkas_support" in item
      or "iis_support" in item
      or conflicts <= len(inherited_conflicts) + 5
      or conflicts % 25 == 0
    ):
      print(json.dumps(item, sort_keys=True), flush=True)

  refinement = synthesize_one_bit_permutation_refinement(
    modinv_gf2_8_permutation(),
    tuple(column for _, column in scaffold),
    initial_conflicts=inherited_conflicts,
    initial_cut_rows=inherited_cuts,
    seed_column=seed[1],
    time_limit=args.time_limit,
    maximum_iterations=args.maximum_iterations,
    progress=progress,
  )
  payload = {
    "relation": "modinv_gf2_8",
    "scaffold": [name for name, _ in scaffold],
    "seed": seed[0],
    "auxiliary_count": 32,
    "status": refinement.status,
    "refinement_column": list(refinement.refinement_column),
    "conflicts": [
      [[row, bit] for row, bit in conflict]
      for conflict in refinement.conflicts
    ],
    "sat_iterations": refinement.sat_iterations,
    "coefficient_checks": refinement.coefficient_checks,
    "lower_rows": refinement.lower_rows,
    "elapsed": refinement.elapsed,
    "message": refinement.message,
    "global_status": None,
    "global_cut_rows": list(inherited_cuts),
    "global_result": None,
  }

  if refinement.status == "candidate":
    semantic_column = [0] * (1 << 16)
    permutation = modinv_gf2_8_permutation()
    for input_value, output_value in enumerate(permutation):
      semantic_column[(input_value << 8) | output_value] = (
        refinement.refinement_column[input_value]
      )
    global_result = synthesize_fixed_permutation_witness_qubo(
      permutation,
      tuple(column for _, column in scaffold) + (tuple(semantic_column),),
      time_limit=args.global_time_limit,
      separator_time_limit=args.separator_time_limit,
      maximum_iterations=1000,
      initial_cut_rows=inherited_cuts,
      progress=lambda item: print(json.dumps(item, sort_keys=True), flush=True),
    )
    payload["global_status"] = global_result.status
    payload["global_cut_rows"] = list(global_result.cut_row_indices)
    payload["global_result"] = asdict(global_result)
    if global_result.status == "candidate":
      payload["status"] = "global-candidate"
      payload["message"] = global_result.message
    elif global_result.status == "infeasible":
      payload["status"] = "global-rejected"
      payload["message"] = (
        "the local refinement was rejected by accumulated global rows; "
        "resume this checkpoint to synthesize another truth column"
      )

  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n")
  print(json.dumps({
    key: payload[key] for key in (
      "status", "global_status", "auxiliary_count", "sat_iterations",
      "coefficient_checks", "lower_rows", "elapsed", "message",
    )
  }, sort_keys=True), flush=True)
  print(args.output)


if __name__ == "__main__":
  main()

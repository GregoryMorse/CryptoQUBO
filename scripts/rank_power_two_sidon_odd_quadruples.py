#!/usr/bin/env python3
"""Scan all four-coordinate all-odd lifts of the width-11 dyadic state."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import time

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = Path(__file__).resolve().parent
for directory in (ROOT, SCRIPTS):
  if str(directory) not in sys.path:
    sys.path.insert(0, str(directory))

from rank_power_two_sidon_radices import radix_candidates
from search_power_two_ambiguous_state_cegar import AmbiguousStateCodebook
from search_power_two_plane_free_radix import (
  affine_planes,
  search_restart,
  selected_rows,
)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--shards", type=int, default=1)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--iterations", type=int, default=5000)
  parser.add_argument("--restarts", type=int, default=1)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not 0 <= args.shard_index < args.shards:
    parser.error("shard index must be in [0, shards)")
  all_extras = tuple(itertools.combinations_with_replacement(range(1, 32, 2), 4))
  extras_for_shard = tuple(
    extras for index, extras in enumerate(all_extras)
    if index % args.shards == args.shard_index
  )
  planes, incidence = affine_planes(7)
  rng = np.random.default_rng(args.seed)
  started = time.time()
  records = []
  positive = None

  def write() -> None:
    payload = {
      "format": "cryptoqubo.power-two-sidon-odd-quadruple-ranking.v1",
      "exponent": 11,
      "fixed_complete_basis_mod_32": [1, 2, 4, 8, 16],
      "candidate_family": "four unordered odd weights modulo 32",
      "family_size": len(all_extras),
      "shards": args.shards,
      "shard_index": args.shard_index,
      "radices_assigned": len(extras_for_shard),
      "radices_completed": len(records),
      "iterations_per_restart": args.iterations,
      "restarts_per_radix": args.restarts,
      "records": sorted(records, key=lambda item: (
        item["best_plane_collisions"], item["extra_weight_quadruple"]
      )),
      "positive_qubo": positive,
      "runtime_seconds": time.time() - started,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_suffix(args.output.suffix + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    temporary.replace(args.output)

  for position, extras in enumerate(extras_for_shard, 1):
    basis = (1, 2, 4, 8, 16, *extras)
    outputs = radix_candidates(basis)
    radix_best = len(planes) + 1
    best_choices = None
    radix_started = time.time()
    for restart in range(1, args.restarts + 1):
      choices, best, _used = search_restart(
        outputs, planes, incidence, rng, args.iterations,
        max(250, args.iterations // 2), 0.03, 0,
        started, restart, verbose=False,
      )
      if best < radix_best:
        radix_best = best
        best_choices = choices.copy()
      if best == 0:
        break
    if best_choices is None:
      raise AssertionError("radix search returned no assignment")
    record = {
      "extra_weight_quadruple": list(extras),
      "state_basis_mod_32": list(basis),
      "best_plane_collisions": radix_best,
      "selected_output_words": [
        int(outputs[index, choice])
        for index, choice in enumerate(best_choices)
      ] if radix_best <= 20 else [],
      "seconds": time.time() - radix_started,
    }
    records.append(record)
    if radix_best == 0:
      codebook = AmbiguousStateCodebook(11, basis, args.seed)
      rows = selected_rows(best_choices, outputs, codebook.input_width)
      primal = codebook.primal(rows)
      record["lp_status"] = int(primal.status)
      record["lp_message"] = primal.message
      if primal.status == 0:
        coefficients = tuple(float(value) for value in primal.x)
        verified, message = codebook.verify(coefficients)
        if not verified:
          raise RuntimeError(message)
        positive = {
          "status": "positive-full-cube-margin",
          "state_basis_mod_32": list(basis),
          "selected_rows": list(rows),
          "coefficients": list(coefficients),
        }
        write()
        print(json.dumps(positive), flush=True)
        return
    if radix_best == 0 or position % 10 == 0:
      write()
      print(json.dumps({
        "completed": position,
        "assigned": len(extras_for_shard),
        "best_in_shard": min(
          item["best_plane_collisions"] for item in records
        ),
        "zero_collision_sections": sum(
          item["best_plane_collisions"] == 0 for item in records
        ),
        "seconds": time.time() - started,
      }), flush=True)
  write()


if __name__ == "__main__":
  main()

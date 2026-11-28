#!/usr/bin/env python3
"""Rank Hall-surviving dyadic radices by global affine-plane collisions."""

from __future__ import annotations

import argparse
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

from search_power_two_ambiguous_state_cegar import nonlinear_state
from search_power_two_plane_free_radix import affine_planes, search_restart


def radix_candidates(basis: tuple[int, ...]) -> np.ndarray:
  values = []
  for input_word in range(128):
    target = nonlinear_state(11, input_word) % 32
    candidates = tuple(
      output for output in range(1 << len(basis))
      if sum(
        ((output >> bit) & 1) * weight
        for bit, weight in enumerate(basis)
      ) % 32 == target
    )
    expected = 1 << (len(basis) - 5)
    if len(candidates) != expected:
      raise AssertionError((basis, input_word, len(candidates)))
    values.append(candidates)
  return np.asarray(values, dtype=np.int16)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--hall-catalog", type=Path, required=True)
  parser.add_argument("--shards", type=int, default=1)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--iterations", type=int, default=2000)
  parser.add_argument("--restarts", type=int, default=1)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not 0 <= args.shard_index < args.shards:
    parser.error("shard index must be in [0, shards)")
  source = json.loads(args.hall_catalog.read_text(encoding="utf-8"))
  triples = [
    tuple(map(int, triple))
    for index, triple in enumerate(source["extra_weight_triples"])
    if index % args.shards == args.shard_index
  ]
  planes, incidence = affine_planes(7)
  rng = np.random.default_rng(args.seed)
  started = time.time()
  records = []

  def write() -> None:
    ranked = sorted(records, key=lambda item: (
      item["best_plane_collisions"], item["extra_weight_triple"]
    ))
    payload = {
      "format": "cryptoqubo.power-two-sidon-radix-ranking.v1",
      "exponent": 11,
      "shards": args.shards,
      "shard_index": args.shard_index,
      "radices_assigned": len(triples),
      "radices_completed": len(records),
      "iterations_per_restart": args.iterations,
      "restarts_per_radix": args.restarts,
      "records": ranked,
      "runtime_seconds": time.time() - started,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_suffix(args.output.suffix + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    temporary.replace(args.output)

  for position, extras in enumerate(triples, 1):
    basis = (1, 2, 4, 8, 16, *extras)
    outputs = radix_candidates(basis)
    radix_best = len(planes) + 1
    best_choices = None
    radix_started = time.time()
    for restart in range(1, args.restarts + 1):
      choices, best, _used = search_restart(
        outputs, planes, incidence, rng, args.iterations,
        max(100, args.iterations // 2), 0.03, 0,
        started, restart, verbose=False,
      )
      if best < radix_best:
        radix_best = best
        best_choices = choices.copy()
      if best == 0:
        break
    if best_choices is None:
      raise AssertionError("radix search returned no assignment")
    records.append({
      "extra_weight_triple": list(extras),
      "state_basis_mod_32": list(basis),
      "best_plane_collisions": radix_best,
      "selected_output_words": [
        int(outputs[index, choice])
        for index, choice in enumerate(best_choices)
      ] if radix_best == 0 else [],
      "seconds": time.time() - radix_started,
    })
    if radix_best == 0 or position % 25 == 0:
      write()
      print(json.dumps({
        "completed": position,
        "assigned": len(triples),
        "best_in_shard": min(
          item["best_plane_collisions"] for item in records
        ),
        "seconds": time.time() - started,
      }), flush=True)
  write()


if __name__ == "__main__":
  main()

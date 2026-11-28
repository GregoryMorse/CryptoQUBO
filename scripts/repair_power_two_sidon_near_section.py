#!/usr/bin/env python3
"""Exactly repair low-collision dyadic Sidon sections in bounded neighborhoods."""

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

from rank_power_two_sidon_radices import radix_candidates
from search_power_two_ambiguous_state_cegar import AmbiguousStateCodebook
from search_power_two_plane_free_radix import affine_planes


def load_near_witnesses(paths: list[Path]) -> list[dict]:
  records = []
  for path in paths:
    payload = json.loads(path.read_text(encoding="utf-8"))
    for record in payload.get("records", ()):
      if record.get("selected_output_words"):
        records.append(record)
  return sorted(records, key=lambda record: (
    record["best_plane_collisions"],
    record.get("extra_weight_quadruple", ()),
  ))


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--ranking", type=Path, action="append", required=True)
  parser.add_argument("--records", type=int, default=4)
  parser.add_argument("--attempts-per-record", type=int, default=4)
  parser.add_argument("--free-extra", type=int, default=8)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  try:
    import z3
  except ImportError as error:
    parser.error(f"z3-solver is required: {error}")

  near = load_near_witnesses(args.ranking)[:args.records]
  if not near:
    parser.error("ranking files contain no checkpointed near-witnesses")
  planes, _incidence = affine_planes(7)
  rng = np.random.default_rng(args.seed)
  started = time.time()
  attempts = []
  positive = None

  def write() -> None:
    payload = {
      "format": "cryptoqubo.power-two-sidon-near-repair.v1",
      "status": "positive-full-cube-margin" if positive else "incomplete",
      "ranking_files": [str(path) for path in args.ranking],
      "records_considered": len(near),
      "free_extra": args.free_extra,
      "attempts": attempts,
      "positive_qubo": positive,
      "runtime_seconds": time.time() - started,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_suffix(args.output.suffix + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    temporary.replace(args.output)

  for record_index, record in enumerate(near):
    basis = tuple(map(int, record["state_basis_mod_32"]))
    seed_outputs = np.asarray(record["selected_output_words"], dtype=np.int16)
    candidates = radix_candidates(basis)
    plane_xor = np.bitwise_xor.reduce(seed_outputs[planes], axis=1)
    bad = np.flatnonzero(plane_xor == 0)
    if len(bad) != int(record["best_plane_collisions"]):
      raise AssertionError("stored witness collision count is inconsistent")
    support = set(map(int, planes[bad].ravel()))
    remaining = np.asarray(sorted(set(range(128)) - support), dtype=np.int16)

    for attempt_index in range(args.attempts_per_record):
      extra_count = min(args.free_extra, len(remaining))
      extras = set(map(int, rng.choice(
        remaining, size=extra_count, replace=False
      ))) if extra_count else set()
      free = sorted(support | extras)
      free_set = set(free)
      words = [
        z3.BitVec(f"w_{record_index}_{attempt_index}_{index}", len(basis))
        if index in free_set
        else z3.BitVecVal(int(seed_outputs[index]), len(basis))
        for index in range(128)
      ]
      solver = z3.Solver()
      solver.set(random_seed=args.seed + 1009 * record_index + attempt_index)
      solver.set(timeout=max(1, int(args.timeout * 1000)))
      if args.threads > 1:
        solver.set(threads=args.threads)
      for index in free:
        solver.add(z3.Or(*[
          words[index] == int(value) for value in candidates[index]
        ]))
      for difference in range(1, 128):
        derivative = [
          words[first] ^ words[first ^ difference]
          for first in range(128) if first < (first ^ difference)
        ]
        solver.add(z3.Distinct(*derivative))
      check_started = time.time()
      result = solver.check()
      attempt = {
        "record_index": record_index,
        "extra_weight_quadruple": record["extra_weight_quadruple"],
        "seed_plane_collisions": len(bad),
        "collision_support_inputs": len(support),
        "free_inputs": len(free),
        "result": str(result),
        "reason_unknown": solver.reason_unknown()
          if result == z3.unknown else None,
        "seconds": time.time() - check_started,
      }
      attempts.append(attempt)
      if result == z3.sat:
        model = solver.model()
        selected = tuple(
          model.evaluate(word, model_completion=True).as_long()
          for word in words
        )
        for difference in range(1, 128):
          derivative = {
            selected[first] ^ selected[first ^ difference]
            for first in range(128) if first < (first ^ difference)
          }
          if len(derivative) != 64:
            raise AssertionError("repair model is not plane-free")
        codebook = AmbiguousStateCodebook(11, basis, args.seed)
        rows = tuple(
          index | (output << codebook.input_width)
          for index, output in enumerate(selected)
        )
        primal = codebook.primal(rows)
        attempt["lp_status"] = int(primal.status)
        attempt["lp_message"] = primal.message
        attempt["selected_output_words"] = list(selected)
        if primal.status == 0:
          coefficients = tuple(float(value) for value in primal.x)
          verified, message = codebook.verify(coefficients)
          if not verified:
            raise RuntimeError(message)
          positive = {
            "state_basis_mod_32": list(basis),
            "selected_rows": list(rows),
            "coefficients": list(coefficients),
          }
          write()
          print(json.dumps({
            "status": "positive-full-cube-margin",
            "basis": list(basis),
            "seconds": time.time() - started,
          }), flush=True)
          return
      write()
      print(json.dumps(attempt), flush=True)
  write()


if __name__ == "__main__":
  main()

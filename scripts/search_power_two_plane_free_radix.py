#!/usr/bin/env python3
"""Construct plane-free ambiguous dyadic state codebooks by local search.

For exponent 11 the nonlinear inverse state is a function on seven input
bits.  A radix with eight output bits supplies eight representatives of each
five-bit state.  This script searches for the additional Sidon property: for
every four distinct inputs with XOR zero, the four chosen output words have
nonzero XOR.  Sidon is a useful structured code property but is *not* a
necessary condition for an ideal real-valued quadratic QUBO.

The generic SAT encoding contains roughly two million four-row clauses.  This
program works on the equivalent 85,344 selected affine planes directly.  A
change at one input touches exactly 2,667 planes, so weighted min-conflicts can
test this stronger structured family far more cheaply.  A plane-free result
still needs the full continuous ideal-QUBO LP before anything is reported as
a QUBO construction; failure to find one says nothing conclusive about the
unrestricted QUBO relation.
"""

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

from search_power_two_ambiguous_state_cegar import (
  AmbiguousStateCodebook,
  parse_basis,
)


def parse_integer_tuple(text: str) -> tuple[int, ...]:
  return tuple(int(item) for item in text.split(",") if item)


def affine_planes(width: int) -> tuple[np.ndarray, np.ndarray]:
  """Return every affine two-plane and its point-to-plane incidence table."""
  size = 1 << width
  planes = []
  for first in range(size):
    for second in range(first + 1, size):
      for third in range(second + 1, size):
        fourth = first ^ second ^ third
        if fourth > third:
          planes.append((first, second, third, fourth))
  plane_array = np.asarray(planes, dtype=np.int16)
  expected = (size // 4) * ((size - 1) * (size - 2) // 6)
  if len(plane_array) != expected:
    raise AssertionError((len(plane_array), expected))
  incident_lists: list[list[int]] = [[] for _ in range(size)]
  for plane_index, plane in enumerate(plane_array):
    for point in plane:
      incident_lists[int(point)].append(plane_index)
  degrees = {len(indices) for indices in incident_lists}
  if len(degrees) != 1:
    raise AssertionError(f"nonuniform affine-plane degrees: {degrees}")
  return plane_array, np.asarray(incident_lists, dtype=np.int32)


def candidate_outputs(codebook: AmbiguousStateCodebook) -> np.ndarray:
  """Decode the radix-output word of every candidate in every input fiber."""
  counts = {len(rows) for rows in codebook.rows_by_group}
  if len(counts) != 1:
    raise ValueError(f"local search needs uniform fibers, got {sorted(counts)}")
  outputs = np.asarray([
    [row >> codebook.input_width for row in rows]
    for rows in codebook.rows_by_group
  ], dtype=np.int16)
  if any(len(set(map(int, row))) != outputs.shape[1] for row in outputs):
    raise AssertionError("a radix fiber contains duplicate output words")
  return outputs


def selected_rows(
    choices: np.ndarray,
    outputs: np.ndarray,
    input_width: int,
) -> tuple[int, ...]:
  return tuple(
    input_word | (int(outputs[input_word, choice]) << input_width)
    for input_word, choice in enumerate(choices)
  )


def search_restart(
    outputs: np.ndarray,
    planes: np.ndarray,
    incidence: np.ndarray,
    rng: np.random.Generator,
    iterations: int,
    breakout_every: int,
    noise: float,
    report_every: int,
    started: float,
    restart: int,
    verbose: bool = True,
    target_collisions: int = 0,
) -> tuple[np.ndarray, int, int]:
  input_count, choice_count = outputs.shape
  choices = rng.integers(choice_count, size=input_count, dtype=np.int16)
  selected = outputs[np.arange(input_count), choices]
  plane_xor = np.bitwise_xor.reduce(selected[planes], axis=1)
  violated = plane_xor == 0
  weights = np.ones(len(planes), dtype=np.int32)
  best_choices = choices.copy()
  best = int(np.count_nonzero(violated))
  last_improvement = 0

  for iteration in range(1, iterations + 1):
    violation_count = int(np.count_nonzero(violated))
    if violation_count < best:
      best = violation_count
      best_choices = choices.copy()
      last_improvement = iteration
      if verbose:
        print(json.dumps({
          "restart": restart,
          "iteration": iteration,
          "best_plane_collisions": best,
          "seconds": time.time() - started,
        }), flush=True)
      if best <= target_collisions:
        return best_choices, best, iteration
    if violation_count == 0:
      return choices, 0, iteration

    bad_planes = np.flatnonzero(violated)
    chosen_plane = int(bad_planes[rng.integers(len(bad_planes))])
    variables = planes[chosen_plane].copy()
    rng.shuffle(variables)
    moves: list[tuple[int, int, int]] = []
    for raw_variable in variables:
      variable = int(raw_variable)
      touched = incidence[variable]
      other_xor = plane_xor[touched] ^ selected[variable]
      touched_weights = weights[touched]
      scores = np.asarray([
        int(np.sum(touched_weights[other_xor == candidate]))
        for candidate in outputs[variable]
      ], dtype=np.int64)
      scores[choices[variable]] = np.iinfo(np.int64).max
      minimum = int(scores.min())
      alternatives = np.flatnonzero(scores == minimum)
      alternative = int(alternatives[rng.integers(len(alternatives))])
      current = int(np.sum(touched_weights[violated[touched]]))
      moves.append((minimum - current, variable, alternative))

    if rng.random() < noise:
      _delta, variable, alternative = moves[rng.integers(len(moves))]
    else:
      best_delta = min(move[0] for move in moves)
      best_moves = [move for move in moves if move[0] == best_delta]
      _delta, variable, alternative = best_moves[rng.integers(len(best_moves))]

    old_output = int(selected[variable])
    new_output = int(outputs[variable, alternative])
    touched = incidence[variable]
    plane_xor[touched] ^= old_output ^ new_output
    violated[touched] = plane_xor[touched] == 0
    choices[variable] = alternative
    selected[variable] = new_output

    if breakout_every and iteration - last_improvement >= breakout_every:
      weights[violated] += 1
      last_improvement = iteration
    if verbose and report_every and iteration % report_every == 0:
      print(json.dumps({
        "restart": restart,
        "iteration": iteration,
        "plane_collisions": int(np.count_nonzero(violated)),
        "best_plane_collisions": best,
        "maximum_breakout_weight": int(weights.max()),
        "seconds": time.time() - started,
      }), flush=True)
  return best_choices, best, iterations


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("exponent", type=int, nargs="?", default=11)
  parser.add_argument(
    "--state-basis", type=parse_basis,
    default=parse_basis("1,2,4,8,16,1,2,4"),
  )
  parser.add_argument("--affine-constant", type=int, default=1)
  parser.add_argument("--affine-weights", type=parse_integer_tuple)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--restarts", type=int, default=20)
  parser.add_argument("--iterations", type=int, default=100000)
  parser.add_argument("--breakout-every", type=int, default=2000)
  parser.add_argument("--noise", type=float, default=0.03)
  parser.add_argument("--report-every", type=int, default=5000)
  parser.add_argument(
    "--stop-at-collisions", type=int, default=0,
    help="checkpoint and stop a restart once this score is reached",
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if args.exponent != 11:
    parser.error("the current affine-plane engine targets exponent 11")
  started = time.time()
  codebook = AmbiguousStateCodebook(
    args.exponent,
    args.state_basis,
    args.seed,
    args.affine_constant,
    args.affine_weights,
  )
  outputs = candidate_outputs(codebook)
  planes, incidence = affine_planes(codebook.input_width)
  rng = np.random.default_rng(args.seed)
  global_choices = None
  global_best = len(planes) + 1
  completed_restarts = 0
  total_iterations = 0
  status = "iteration-limit"
  coefficients: tuple[float, ...] = ()
  lp_status = None
  lp_message = None

  for restart in range(1, args.restarts + 1):
    choices, best, used = search_restart(
      outputs, planes, incidence, rng, args.iterations,
      args.breakout_every, args.noise, args.report_every,
      started, restart, target_collisions=args.stop_at_collisions,
    )
    completed_restarts = restart
    total_iterations += used
    if best < global_best:
      global_best = best
      global_choices = choices.copy()
    if best <= args.stop_at_collisions and best != 0:
      status = "collision-target-reached"
      break
    if best != 0:
      continue
    rows = selected_rows(choices, outputs, codebook.input_width)
    primal = codebook.primal(rows)
    lp_status = int(primal.status)
    lp_message = primal.message
    if primal.status == 0:
      candidate = tuple(float(value) for value in primal.x)
      verified, message = codebook.verify(candidate)
      if not verified:
        raise RuntimeError(message)
      coefficients = candidate
      status = "positive-full-cube-margin"
      global_choices = choices.copy()
      break
    status = "plane-free-lp-infeasible"
    # Preserve the first plane-free witness.  Different plane-free sections
    # can still have different continuous separability, so keep restarting.

  if global_choices is None:
    raise AssertionError("local search failed to retain an assignment")
  rows = selected_rows(global_choices, outputs, codebook.input_width)
  payload = {
    "format": "cryptoqubo.power-two-plane-free-radix.v1",
    "status": status,
    "exponent": args.exponent,
    "state_basis": list(args.state_basis),
    "affine_constant": args.affine_constant,
    "affine_weights": (
      list(args.affine_weights) if args.affine_weights is not None else None
    ),
    "seed": args.seed,
    "restarts_completed": completed_restarts,
    "total_iterations": total_iterations,
    "affine_planes": len(planes),
    "planes_per_input": incidence.shape[1],
    "representatives_per_input": outputs.shape[1],
    "best_plane_collisions": global_best,
    "selected_choice_indices": list(map(int, global_choices)),
    "selected_output_words": [
      int(outputs[index, choice])
      for index, choice in enumerate(global_choices)
    ],
    "selected_rows": list(rows),
    "lp_status": lp_status,
    "lp_message": lp_message,
    "coefficients": list(coefficients),
    "runtime_seconds": time.time() - started,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({
    "status": status,
    "best_plane_collisions": global_best,
    "restarts": completed_restarts,
    "runtime_seconds": time.time() - started,
  }), flush=True)


if __name__ == "__main__":
  main()

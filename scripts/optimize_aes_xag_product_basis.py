"""Fast local search over exact product bases of published AES XAGs."""

from __future__ import annotations

import argparse
from pathlib import Path
import random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from compiler import aes_xag_qubo as aes_xag


def metrics(gate_masks, output_masks):
  encoding = aes_xag._compile_masked_xag(gate_masks, output_masks)
  return (
    encoding.auxiliary_count,
    sum(first != second for first, second, _ in encoding.terms),
    encoding.maximum_absolute_coefficient,
  )


def optimize(gate_masks, output_masks, restarts, seed, mode_count):
  random_source = random.Random(seed)
  cache = {}

  def evaluate(modes):
    key = tuple(modes)
    if key not in cache:
      rebased = aes_xag.rebase_xag_products(
        gate_masks, output_masks, key
      )
      cache[key] = metrics(*rebased)
    return cache[key]

  best_modes = [0] * len(gate_masks)
  best = evaluate(best_modes)
  print("baseline", best, flush=True)
  for restart in range(restarts):
    modes = (
      [0] * len(gate_masks)
      if restart == 0
      else [random_source.randrange(mode_count) for _ in gate_masks]
    )
    score = evaluate(modes)
    improved = True
    while improved:
      improved = False
      order = list(range(len(modes)))
      random_source.shuffle(order)
      for gate in order:
        old_mode = modes[gate]
        candidates = []
        for mode in range(mode_count):
          modes[gate] = mode
          candidates.append((evaluate(modes), mode))
        candidate_score, candidate_mode = min(candidates)
        modes[gate] = candidate_mode
        if candidate_score < score:
          score = candidate_score
          improved = True
        # Retain neutral moves within this sweep to cross small plateaus, but
        # only a strict improvement schedules another complete sweep.
        if score < best:
          best, best_modes = score, list(modes)
          print(
            f"restart={restart} best={best} modes={tuple(best_modes)}",
            flush=True,
          )
    print(f"restart={restart} local={score}", flush=True)
  return best, tuple(best_modes), len(cache)


def main():
  parser = argparse.ArgumentParser()
  parser.add_argument(
    "--circuit", choices=("29", "32", "inverse34"), default="32"
  )
  parser.add_argument("--restarts", type=int, default=8)
  parser.add_argument("--seed", type=int, default=1)
  parser.add_argument(
    "--linear-only", action="store_true",
    help="search only the three uncomplemented product bases",
  )
  args = parser.parse_args()
  choices = {
    "29": (aes_xag.AES29_GATE_MASKS, aes_xag.AES29_OUTPUT_MASKS),
    "32": (aes_xag._NIST32_GATE_MASKS, aes_xag._NIST32_OUTPUT_MASKS),
    "inverse34": (
      aes_xag._NIST34_INVERSE_GATE_MASKS,
      aes_xag._NIST34_INVERSE_OUTPUT_MASKS,
    ),
  }
  best, modes, evaluations = optimize(
    *choices[args.circuit],
    args.restarts,
    args.seed,
    3 if args.linear_only else 12,
  )
  print(f"best={best}")
  print(f"modes={modes}")
  print(f"evaluations={evaluations}")


if __name__ == "__main__":
  main()

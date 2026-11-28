#!/usr/bin/env python3
"""Fast sufficient census of every five-weight r=10 contribution codebook."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import evaluate_qubo  # noqa: E402
from scripts.search_dyadic_contribution_codebook import _target  # noqa: E402
from scripts.search_dyadic_contribution_stripped import _lift  # noqa: E402


def _bits(value: int, width: int) -> tuple[int, ...]:
  return tuple((value >> shift) & 1 for shift in range(width - 1, -1, -1))


def _features(bits: tuple[int, ...]) -> tuple[int, ...]:
  return (
    1,
    *bits,
    *(bits[i] * bits[j]
      for i in range(len(bits)) for j in range(i + 1, len(bits))),
  )


def _codebooks():
  state_bits = tuple(_bits(state, 5) for state in range(32))
  for weights in itertools.combinations_with_replacement(range(16), 5):
    decoded = tuple(
      sum(weight * bit for weight, bit in zip(weights, bits)) % 16
      for bits in state_bits
    )
    if len(set(decoded)) == 16:
      yield weights, decoded


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--shard-index", type=int, required=True)
  parser.add_argument("--shard-count", type=int, required=True)
  parser.add_argument("--bound", type=int, default=4096)
  parser.add_argument("--candidate-timeout", type=float, default=5)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--all-offsets", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not 0 <= args.shard_index < args.shard_count:
    raise ValueError("invalid shard")

  import gurobipy as gp
  from gurobipy import GRB

  _table, codes, _seeds, offset, inputs, _states = _target()
  if any(codes[row] != codes[row & 63] for row in range(512)):
    raise AssertionError("free-port check failed")
  state_bits = tuple(_bits(state, 5) for state in range(32))
  features = {
    (input_word, state): _features((*_bits(input_word, 6), *state_bits[state]))
    for input_word in range(64) for state in range(32)
  }
  counters = {
    "tested": 0, "sat": 0, "infeasible": 0,
    "timeout": 0, "other": 0,
  }
  positives = []
  start = time.monotonic()
  candidates = (
    (weights, decoded, target_offset)
    for weights, decoded in _codebooks()
    for target_offset in (range(16) if args.all_offsets else (0,))
  )
  for candidate_index, (weights, decoded, target_offset) in enumerate(candidates):
    if candidate_index % args.shard_count != args.shard_index:
      continue
    model = gp.Model(f"grouped_code_{candidate_index}")
    model.Params.OutputFlag = 0
    model.Params.TimeLimit = args.candidate_timeout
    model.Params.Threads = args.threads
    model.Params.MIPGap = 0
    q = model.addVars(67, lb=-args.bound, ub=args.bound,
                      vtype=GRB.INTEGER, name="q")

    def energy(input_word: int, state: int):
      return gp.quicksum(
        value * q[index]
        for index, value in enumerate(features[input_word, state]) if value
      )

    valid_by_residue = {
      residue: tuple(state for state, value in enumerate(decoded)
                     if value == residue)
      for residue in range(16)
    }
    for input_word in range(64):
      expected = (codes[input_word] - target_offset) % 16
      valid_states = valid_by_residue[expected]
      valid_energies = []
      for state in range(32):
        expression = energy(input_word, state)
        if state in valid_states:
          model.addConstr(expression >= 0)
          valid_energies.append(expression)
        else:
          model.addConstr(expression >= 1)
      # Integral nonnegative energies with sum <= r-1 force one member to 0.
      model.addConstr(gp.quicksum(valid_energies) <= len(valid_energies) - 1)
    model.setObjective(0.0, GRB.MINIMIZE)
    model.optimize()
    counters["tested"] += 1
    if model.SolCount:
      reduced = tuple(int(round(q[index].X)) for index in range(67))
      full = _lift(reduced)
      for input_word in range(512):
        zero = False
        for state in range(32):
          value = evaluate_qubo(full, (*_bits(input_word, 9), *state_bits[state]))
          valid = decoded[state] == (codes[input_word] - target_offset) % 16
          if value < 0 or (not valid and value == 0):
            raise AssertionError((weights, input_word, state, value, valid))
          zero |= valid and value == 0
        if not zero:
          raise AssertionError((weights, input_word, "missing zero"))
      counters["sat"] += 1
      positives.append({
        "candidate_index": candidate_index,
        "target_offset_mod16": target_offset,
        "weights_mod16": list(weights),
        "decoder_state_weights": [64 * weight for weight in weights],
        "representation_counts": [len(valid_by_residue[r]) for r in range(16)],
        "coefficients": list(full),
        "maximum_absolute_coefficient": max(map(abs, full)),
        "nnz": sum(value != 0 for value in full),
        "runtime_seconds": model.Runtime,
      })
      # One verified construction is enough; coefficient polish can follow.
      break
    if model.Status == GRB.INFEASIBLE:
      counters["infeasible"] += 1
    elif model.Status == GRB.TIME_LIMIT:
      counters["timeout"] += 1
    else:
      counters["other"] += 1

  payload = {
    "format": "cryptoqubo.dyadic-contribution-grouped-code-scan.v1",
    "status": "sat" if positives else "no_hit_in_sufficient_model",
    "shard_index": args.shard_index,
    "shard_count": args.shard_count,
    "coefficient_bound": args.bound,
    "candidate_timeout": args.candidate_timeout,
    "all_offsets": args.all_offsets,
    "counters": counters,
    "positives": positives,
    "decoder_offset": (
      (offset + 64 * positives[0]["target_offset_mod16"]) % 1024
      if positives else offset
    ),
    "decoder_input_weights": [signal.weight for signal in reversed(inputs)],
    "elapsed_seconds": time.monotonic() - start,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({"status": payload["status"], **counters,
                    "elapsed_seconds": payload["elapsed_seconds"]}))


if __name__ == "__main__":
  main()

#!/usr/bin/env python3
"""Exact CEGAR for a 21-variable affine max-Q2 leaf modulo 512.

One right-hand affine coordinate of the compact 20-variable leaf is split
into two coordinates constrained only by the synthesized QUBO.  A master
chooses the split weight and all bounded integer coefficients jointly.  Full
Boolean-cube separation is added lazily; timeout is always reported unknown.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))


def features(words: np.ndarray, width: int) -> np.ndarray:
  words = np.asarray(words, dtype=np.uint32)
  bits = ((words[:, None] >> np.arange(width)) & 1).astype(np.int8)
  first, second = np.triu_indices(width, 1)
  return np.concatenate((
    bits, bits[:, first] * bits[:, second],
    np.ones((len(words), 1), dtype=np.int8),
  ), axis=1)


def energy(words: np.ndarray, q, width: int) -> np.ndarray:
  words = np.asarray(words, dtype=np.uint32)
  q = tuple(map(int, q))
  result = np.full(len(words), q[-1], dtype=np.int16)
  bits = [((words >> index) & 1).astype(np.int16) for index in range(width)]
  for index, value in enumerate(q[:width]):
    if value:
      result += value * bits[index]
  cursor = width
  for first in range(width):
    for second in range(first + 1, width):
      value = q[cursor]
      cursor += 1
      if value:
        result += value * bits[first] * bits[second]
  return result


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--duplicate", type=int, choices=(12, 13), required=True)
  parser.add_argument("--gauge", type=int, default=4366)
  parser.add_argument("--timeout", type=float, default=600)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--batch", type=int, default=32768)
  parser.add_argument(
    "--constant-bound", type=int, default=64,
    help="bound on the physically irrelevant additive energy offset",
  )
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--fixed-routed-weight", type=int)
  parser.add_argument("--minimize-distance", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  import gurobipy as gp

  cache = json.loads((
    ROOT / "sat_qubo/data/qubo_mod_n_eq_k_affine_dyadic.json"
  ).read_text(encoding="utf-8"))
  parent = next(row for row in cache["entries"] if row["modulus"] == 512)
  old_width = int(parent["variables"])
  width = old_width + 1
  left_width = len(parent["left_basis"])
  if args.duplicate < left_width:
    raise ValueError("this experiment splits one of the right coordinates")

  offsets = [int(parent["left_offset"]), int(parent["right_offset"])]
  directions = [list(map(int, parent["left_basis"])),
                list(map(int, parent["right_basis"]))]
  for side, start in ((0, 0), (1, left_width)):
    for local, weight in enumerate(tuple(directions[side])):
      index = start + local
      if (args.gauge >> index) & 1:
        offsets[side] = (offsets[side] + weight) % 512
        directions[side][local] = (-weight) % 512
  duplicate_local = args.duplicate - left_width
  original_weight = directions[1][duplicate_local]
  split_weights = tuple(
    weight for weight in range(1, 512)
    if (original_weight - weight) % 512 != 0
  )

  witness_words = []
  for _semantic, original, _auxiliary in parent["zero_witnesses"]:
    transformed = tuple(
      int(bit) ^ ((args.gauge >> index) & 1)
      for index, bit in enumerate(original)
    )
    lifted = transformed + (transformed[args.duplicate],)
    witness_words.append(sum(bit << index for index, bit in enumerate(lifted)))
  witness_words = np.asarray(witness_words, dtype=np.uint32)

  model = gp.Model("dyadic512_affine_copy_benders")
  model.Params.OutputFlag = 0
  model.Params.Threads = args.threads
  model.Params.Seed = args.seed
  model.Params.MIPFocus = 1
  model.Params.IntegralityFocus = 1
  model.Params.TimeLimit = args.timeout
  model.Params.SoftMemLimit = 8.0
  q = model.addMVar(
    width * (width + 1) // 2 + 1,
    lb=-2, ub=2, vtype=gp.GRB.INTEGER, name="q",
  )
  q[-1].LB = -args.constant_bound
  q[-1].UB = args.constant_bound
  select = model.addVars(split_weights, vtype=gp.GRB.BINARY, name="weight")
  model.addConstr(gp.quicksum(select.values()) == 1)
  if args.fixed_routed_weight is not None:
    if args.fixed_routed_weight not in split_weights:
      raise ValueError("fixed routed weight makes one split direction zero")
    for weight in split_weights:
      select[weight].LB = float(weight == args.fixed_routed_weight)
      select[weight].UB = float(weight == args.fixed_routed_weight)
  model.addMConstr(
    features(witness_words, width), q, gp.GRB.EQUAL,
    np.zeros(len(witness_words)), name="known_zero",
  )
  # Warm start from the exact nonnegative gauge-and-copy lift.  It already
  # obeys max-Q2 and the 256 required zeros; only its 64 off-copy zeros need
  # to be separated by joint coefficient/radix re-synthesis.
  parent_q = tuple(map(int, parent["coefficients"]))
  old_linear = list(parent_q[:old_width])
  old_pairs = {}
  cursor = old_width
  for first in range(old_width):
    for second in range(first + 1, old_width):
      old_pairs[first, second] = parent_q[cursor]
      cursor += 1
  old_constant = parent_q[cursor]
  fixed = [(args.gauge >> index) & 1 for index in range(old_width)]
  signs = [1 - 2 * bit for bit in fixed]
  gauge_constant = old_constant + sum(
    old_linear[index] * fixed[index] for index in range(old_width)
  ) + sum(
    value * fixed[first] * fixed[second]
    for (first, second), value in old_pairs.items()
  )
  gauge_linear = [
    signs[index] * (
      old_linear[index] + sum(
        old_pairs[min(index, other), max(index, other)] * fixed[other]
        for other in range(old_width) if other != index
      )
    )
    for index in range(old_width)
  ]
  gauge_pairs = {
    pair: value * signs[pair[0]] * signs[pair[1]]
    for pair, value in old_pairs.items()
  }
  other = 13 if args.duplicate == 12 else 12
  coupling_pair = min(other, args.duplicate), max(other, args.duplicate)
  coupling = gauge_pairs[coupling_pair]
  routed = 1 if coupling == 3 else -1
  gauge_pairs[coupling_pair] = coupling - routed
  warm_linear = [*gauge_linear, 1]
  warm_linear[args.duplicate] += 1
  warm_pairs = dict(gauge_pairs)
  warm_pairs[min(other, old_width), max(other, old_width)] = routed
  warm_pairs[min(args.duplicate, old_width), max(args.duplicate, old_width)] = -2
  warm = [*warm_linear]
  for first in range(width):
    for second in range(first + 1, width):
      warm.append(warm_pairs.get((first, second), 0))
  warm.append(gauge_constant)
  # A Boolean gauge can enlarge the additive constant even when every
  # hardware field/coupler is bounded.  The catalog deliberately bounds the
  # complete normalized polynomial, including that zero-energy offset, so an
  # out-of-box constant is not supplied as an infeasible MIP start.
  if (
      max(map(abs, warm[:-1])) <= 2
      and abs(warm[-1]) <= args.constant_bound
  ):
    q.Start = np.asarray(warm, dtype=float)
  initial_weight = (
    args.fixed_routed_weight
    if args.fixed_routed_weight is not None else split_weights[0]
  )
  for weight in split_weights:
    select[weight].Start = float(weight == initial_weight)
  if args.minimize_distance:
    deviation = model.addMVar(len(warm), lb=0, name="deviation")
    model.addConstr(deviation >= q - np.asarray(warm, dtype=float))
    model.addConstr(deviation >= np.asarray(warm, dtype=float) - q)
    model.setObjective(deviation.sum(), gp.GRB.MINIMIZE)
  else:
    model.setObjective(0.0)

  all_words = np.arange(1 << width, dtype=np.uint32)
  bits = [((all_words >> index) & 1).astype(np.int64) for index in range(width)]
  left = np.full(len(all_words), offsets[0], dtype=np.int64)
  right_without_split = np.full(len(all_words), offsets[1], dtype=np.int64)
  for index, weight in enumerate(directions[0]):
    left += weight * bits[index]
  for local, weight in enumerate(directions[1]):
    global_index = left_width + local
    if global_index != args.duplicate:
      right_without_split += weight * bits[global_index]
  left %= 512
  right_without_split %= 512
  duplicate_bit = bits[args.duplicate]
  routed_bit = bits[-1]

  started = time.monotonic()
  rounds = 0
  active_nonnegative = set(map(int, witness_words))
  active_invalid: dict[int, set[int]] = {}
  status = "unknown"
  result = ()
  chosen_weight = None
  while time.monotonic() - started < args.timeout:
    model.Params.TimeLimit = max(0.01, args.timeout - (time.monotonic() - started))
    model.optimize()
    rounds += 1
    if model.Status == gp.GRB.INFEASIBLE:
      status = "unsat_family"
      break
    if not model.SolCount:
      break
    candidate = tuple(int(round(value)) for value in q.X)
    chosen_weight = max(split_weights, key=lambda value: select[value].X)
    kept_weight = (original_weight - chosen_weight) % 512
    right = (
      right_without_split
      + kept_weight * duplicate_bit
      + chosen_weight * routed_bit
    ) % 512
    margin = ((left * right) % 512 != 1).astype(np.int16)
    candidate_energy = energy(all_words, candidate, width)

    negative = np.flatnonzero(candidate_energy < 0)
    new_negative = [
      int(row) for row in negative if int(row) not in active_nonnegative
    ][:args.batch]
    if new_negative:
      rows = np.asarray(new_negative, dtype=np.uint32)
      model.addMConstr(
        features(rows, width), q, gp.GRB.GREATER_EQUAL,
        np.zeros(len(rows)), name=f"nonnegative_{rounds}",
      )
      active_nonnegative.update(new_negative)
      continue

    violated = np.flatnonzero(candidate_energy < margin)
    learned = active_invalid.setdefault(chosen_weight, set())
    new_violated = [
      int(row) for row in violated if int(row) not in learned
    ][:args.batch]
    if new_violated:
      for row in new_violated:
        vector = features(np.asarray([row], dtype=np.uint32), width)[0]
        model.addConstr(
          gp.LinExpr(vector.tolist(), q.tolist()) >= select[chosen_weight],
          name=f"invalid_{chosen_weight}_{row}",
        )
      learned.update(new_violated)
      continue

    result = candidate
    status = "sat"
    break

  verified = False
  verification = "no certificate"
  if result:
    chosen_weight = int(chosen_weight)
    kept_weight = (original_weight - chosen_weight) % 512
    right = (
      right_without_split
      + kept_weight * duplicate_bit
      + chosen_weight * routed_bit
    ) % 512
    final_energy = energy(all_words, result, width)
    valid = (left * right) % 512 == 1
    verified = bool(
      np.all(final_energy >= 0)
      and np.all(final_energy[~valid] >= 1)
      and np.all(final_energy[witness_words] == 0)
    )
    verification = "verified exhaustive 2^21 cube" if verified else "failed"
    if not verified:
      raise AssertionError("candidate failed exhaustive verification")

  payload = {
    "format": "cryptoqubo.dyadic512-affine-copy-benders.v1",
    "status": status,
    "gauge": args.gauge,
    "duplicate": args.duplicate,
    "variables": width,
    "coefficient_bound": 2,
    "constant_bound": args.constant_bound,
    "fixed_routed_weight": args.fixed_routed_weight,
    "minimize_distance": args.minimize_distance,
    "rounds": rounds,
    "active_nonnegative": len(active_nonnegative),
    "active_invalid_by_weight": {
      str(key): len(value) for key, value in active_invalid.items()
    },
    "seconds": time.monotonic() - started,
    "chosen_routed_weight": chosen_weight,
    "verified": verified,
    "verification": verification,
    "coefficients": list(result),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "duplicate", "rounds", "active_nonnegative",
    "active_invalid_by_weight", "seconds", "chosen_routed_weight",
    "verified",
  )}), flush=True)
  model.dispose()


if __name__ == "__main__":
  main()

#!/usr/bin/env python3
"""Joint decoder/ideal-QUBO Benders search for compact dyadic leaves.

The master chooses an exact affine decoder modulo ``2**r`` with a fixed
number of freely synthesized Boolean state coordinates.  For every odd input
residue it selects one state word whose affine value is the modular inverse.
The continuous oracle then asks whether those selected rows are exactly the
zero set of a globally nonnegative quadratic polynomial.  A Farkas conflict
is rechecked after relaxing every unrelated semantic row; only that sound
semantic core is returned to the decoder master.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
from math import gcd, lcm
from pathlib import Path
import sys
import time

import numpy as np
from scipy import sparse
from scipy.optimize import linprog


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import qubo_features  # noqa: E402
from scripts.search_dyadic_five_state_transversal_benders import (  # noqa: E402
  _expand_full_relation_affine_orbit,
  _read_imported_cuts,
  _setup,
)


def _integerize(values, maximum_denominator=1_000_000):
  rationals = [Fraction(float(value)).limit_denominator(maximum_denominator)
               for value in values]
  denominator = 1
  for value in rationals:
    denominator = lcm(denominator, value.denominator)
  integers = [value.numerator * (denominator // value.denominator)
              for value in rationals]
  divisor = 0
  for value in integers:
    divisor = gcd(divisor, abs(value))
  if not divisor:
    raise ValueError("zero separator")
  return tuple(value // divisor for value in integers)


def _problem(exponent: int, state_count: int):
  if exponent != 10 or state_count != 5:
    raise NotImplementedError("the first audited frontier is r=10, s=5")
  _source, warm_offset, warm_weights, bits, features, _margins, labels, inherited, packed = _setup()
  input_count = exponent - 1
  if bits.shape[1] != input_count + state_count:
    raise AssertionError("unexpected source width")
  packed_to_row = {value: row for row, value in enumerate(packed)}
  if len(packed_to_row) != 1 << input_count:
    raise AssertionError("input coordinates do not form a cube")
  targets = tuple(pow(1 + 2 * row, -1, 1 << exponent)
                  for row in range(1 << input_count))
  warm_words = tuple(labels[row][inherited[row]]
                     for row in range(1 << input_count))
  # Canonicalize every state coefficient into [0,2**(r-1)] by complementing
  # its freely chosen Boolean column, then sort the interchangeable ports.
  modulus = 1 << exponent
  input_weights = list(map(int, warm_weights[:input_count]))
  state_weights = list(map(int, warm_weights[input_count:]))
  words = list(warm_words)
  offset = int(warm_offset)
  for state, weight in enumerate(tuple(state_weights)):
    if weight > modulus // 2:
      offset = (offset + weight) % modulus
      state_weights[state] = modulus - weight
      mask = 1 << (state_count - 1 - state)
      words = [word ^ mask for word in words]
  order = tuple(sorted(range(state_count), key=lambda i: (state_weights[i], i)))
  state_weights = [state_weights[i] for i in order]
  reordered = []
  for word in words:
    new_word = 0
    for target_state, source_state in enumerate(order):
      bit = (word >> (state_count - 1 - source_state)) & 1
      new_word |= bit << (state_count - 1 - target_state)
    reordered.append(new_word)
  warm = {
    "offset": offset,
    "input_weights": tuple(input_weights),
    "state_weights": tuple(state_weights),
    "words": tuple(reordered),
  }
  # Recheck the canonicalized warm decoder exactly.
  for row, word in enumerate(warm["words"]):
    input_word = packed[row]
    input_bits = tuple((input_word >> (input_count - 1 - bit)) & 1
                       for bit in range(input_count))
    state_bits = tuple((word >> (state_count - 1 - bit)) & 1
                       for bit in range(state_count))
    represented = warm["offset"] + sum(
      bit * weight for bit, weight in zip(
        (*input_bits, *state_bits),
        (*warm["input_weights"], *warm["state_weights"]),
      )
    )
    if represented % modulus != targets[row]:
      raise AssertionError("canonical warm decoder is invalid")
  return (bits, features, tuple(packed), packed_to_row, targets, warm,
          tuple(tuple(pair) for pair in labels))


def _margins(packed, words, state_count, rows=None):
  margins = np.zeros((1 << (len(packed).bit_length() - 1 + state_count)),
                     dtype=np.float64)
  semantic_rows = range(len(words)) if rows is None else rows
  width = 1 << state_count
  for row in semantic_rows:
    start = packed[row] << state_count
    margins[start:start + width] = 1.0
    margins[start | words[row]] = 0.0
  return margins


def _partial_infeasible(features, packed, words, state_count, rows):
  margins = _margins(packed, words, state_count, rows)
  selected = [(packed[row] << state_count) | words[row] for row in rows]
  result = linprog(
    np.zeros(features.shape[1]), A_ub=-features, b_ub=-margins,
    A_eq=features[selected], b_eq=np.zeros(len(selected)),
    bounds=[(None, None)] * features.shape[1], method="highs",
  )
  return result.status == 2


def _shrink(features, packed, words, state_count, core, deadline):
  rows = list(core)
  # Remove large blocks first.  Farkas supports are often 50--70 rows while
  # their irreducible semantic cores are below ten; chunk deletion reaches
  # that scale in logarithmically many LPs before the fine greedy pass.
  block = max(1, len(rows) // 2)
  while block > 1 and time.monotonic() < deadline:
    position = 0
    while position < len(rows) and time.monotonic() < deadline:
      trial = rows[:position] + rows[position + block:]
      if trial and _partial_infeasible(
          features, packed, words, state_count, trial):
        rows = trial
      else:
        position += block
    block //= 2
  changed = True
  while changed and time.monotonic() < deadline:
    changed = False
    for position in range(len(rows) - 1, -1, -1):
      if time.monotonic() >= deadline:
        return tuple(rows)
      trial = rows[:position] + rows[position + 1:]
      if trial and _partial_infeasible(
          features, packed, words, state_count, trial):
        rows = trial
        changed = True
  return tuple(rows)


def _oracle(bits, features, packed, packed_to_row, words, state_count,
            timeout, selected_rows=None):
  import gurobipy as gp
  from gurobipy import GRB

  semantic_rows = (tuple(range(len(words))) if selected_rows is None
                   else tuple(selected_rows))
  margins = _margins(packed, words, state_count, semantic_rows)
  selected_indices = tuple(
    (packed[row] << state_count) | words[row] for row in semantic_rows
  )
  model = gp.Model("free-state-decoder-separator")
  model.Params.OutputFlag = 0
  model.Params.Threads = 1
  model.Params.TimeLimit = max(0.01, timeout)
  model.Params.DualReductions = 0
  model.Params.InfUnbdInfo = 1
  q = model.addMVar(features.shape[1], lb=-GRB.INFINITY, name="q")
  inequalities = model.addMConstr(features, q, GRB.GREATER_EQUAL, margins)
  equalities = []
  for row, index in zip(semantic_rows, selected_indices):
    equalities.append(model.addConstr(
      gp.quicksum(int(value) * q[position]
                  for position, value in enumerate(features[index].toarray()[0])
                  if value) == 0,
      name=f"selected_{row}",
    ))
  model.setObjective(0.0)
  model.optimize()
  if model.SolCount:
    coefficients = _integerize(q.X)
    model.dispose()
    return "sat", coefficients, ()
  if model.Status != GRB.INFEASIBLE:
    model.dispose()
    return "unknown", None, ()
  core = set()
  inequality_duals = np.asarray(inequalities.FarkasDual).reshape(-1)
  for index in np.flatnonzero(np.abs(inequality_duals) > 1e-9):
    packed_input = int(index) >> state_count
    row = packed_to_row.get(packed_input)
    if row is not None and row in semantic_rows:
      core.add(row)
  for row, constraint in zip(semantic_rows, equalities):
    if abs(float(constraint.FarkasDual)) > 1e-9:
      core.add(row)
  model.dispose()
  if not core:
    core = set(semantic_rows)
  core = tuple(sorted(core))
  if not _partial_infeasible(features, packed, words, state_count, core):
    core = semantic_rows
  return "infeasible", None, core


def _read_free_state_cuts(paths: tuple[Path, ...], exponent: int,
                          state_count: int):
  records = set()
  expanded = []
  for raw in paths:
    expanded.extend(sorted(raw.glob("*.json")) if raw.is_dir() else [raw])
  for path in expanded:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if payload.get("format") != "cryptoqubo.dyadic-free-state-decoder-benders.v1":
      continue
    if int(payload["exponent"]) != exponent or int(payload["state_count"]) != state_count:
      raise ValueError(f"incompatible free-state cut artifact: {path}")
    for record in payload.get("cuts", ()):
      rows = tuple(map(int, record["rows"]))
      words = tuple(map(int, record["words"]))
      if not rows or len(rows) != len(words):
        raise ValueError(f"malformed free-state cut: {path}")
      if len(set(rows)) != len(rows):
        raise ValueError(f"duplicate row in free-state cut: {path}")
      if any(not 0 <= word < (1 << state_count) for word in words):
        raise ValueError(f"state word outside range: {path}")
      records.add(tuple(sorted(zip(rows, words))))
  return tuple(sorted(records))


def search(exponent: int, state_count: int, timeout: float,
           maximum_iterations: int, threads: int, seed: int,
           shrink_seconds: float,
           fixed_state_weights: tuple[int, ...] = (),
           fixed_input_weights: tuple[int, ...] = (),
           verbose: bool = False,
           fixed_transversal_cuts: tuple[Path, ...] = (),
           free_state_cuts: tuple[Path, ...] = (),
           state_weight_quantum: int = 1) -> dict:
  import gurobipy as gp
  from gurobipy import GRB

  started = time.monotonic()
  deadline = started + timeout
  bits, features, packed, packed_to_row, targets, warm, fixed_labels = _problem(
    exponent, state_count,
  )
  input_count = exponent - 1
  row_count = 1 << input_count
  word_count = 1 << state_count
  modulus = 1 << exponent

  master = gp.Model("free-state-dyadic-decoder-master")
  master.Params.OutputFlag = int(verbose)
  master.Params.Threads = max(1, threads)
  master.Params.Seed = seed
  offset = master.addVar(vtype=GRB.INTEGER, lb=0, ub=modulus - 1,
                         name="offset")
  input_weights = master.addVars(input_count, vtype=GRB.INTEGER,
                                 lb=0, ub=modulus - 1, name="input_weight")
  state_weights = master.addVars(state_count, vtype=GRB.INTEGER,
                                 lb=0, ub=modulus // 2,
                                 name="state_weight")
  if state_weight_quantum <= 0 or (modulus // 2) % state_weight_quantum:
    raise ValueError("state-weight quantum must divide half the modulus")
  if state_weight_quantum > 1:
    state_units = master.addVars(
      state_count, vtype=GRB.INTEGER, lb=0,
      ub=(modulus // 2) // state_weight_quantum, name="state_weight_unit",
    )
    for state in range(state_count):
      master.addConstr(
        state_weights[state] == state_weight_quantum * state_units[state]
      )
  for state in range(state_count - 1):
    master.addConstr(state_weights[state] <= state_weights[state + 1])
  if fixed_state_weights:
    if len(fixed_state_weights) != state_count:
      raise ValueError("fixed state-weight count does not match state count")
    if tuple(sorted(fixed_state_weights)) != fixed_state_weights:
      raise ValueError("fixed state weights must be sorted")
    for state, value in enumerate(fixed_state_weights):
      master.addConstr(state_weights[state] == value)
  if fixed_input_weights:
    if len(fixed_input_weights) != input_count:
      raise ValueError("fixed input-weight count does not match input width")
    for bit, value in enumerate(fixed_input_weights):
      master.addConstr(input_weights[bit] == value)
  state_bit = master.addVars(row_count, state_count, vtype=GRB.BINARY,
                             name="state")
  weighted = master.addVars(row_count, state_count, vtype=GRB.INTEGER,
                            lb=0, ub=modulus // 2, name="weighted")
  carry = master.addVars(row_count, vtype=GRB.INTEGER, lb=-1,
                         ub=input_count + state_count + 2, name="carry")
  for row in range(row_count):
    for state in range(state_count):
      master.addConstr(weighted[row, state] <= state_weights[state])
      master.addConstr(weighted[row, state]
                       <= (modulus // 2) * state_bit[row, state])
      master.addConstr(weighted[row, state] >= state_weights[state]
                       - (modulus // 2) * (1 - state_bit[row, state]))
    input_bits = tuple(
      (packed[row] >> (input_count - 1 - bit)) & 1
      for bit in range(input_count)
    )
    master.addConstr(
      offset
      + gp.quicksum(input_bits[bit] * input_weights[bit]
                    for bit in range(input_count) if input_bits[bit])
      + gp.quicksum(weighted[row, state] for state in range(state_count))
      - modulus * carry[row] == targets[row]
    )
  master.setObjective(0.0)

  imported_compact = _read_imported_cuts(fixed_transversal_cuts)
  imported_records, imported_automorphisms = (
    _expand_full_relation_affine_orbit(imported_compact, fixed_labels)
    if imported_compact else ((), 0)
  )
  for record in imported_records:
    master.addConstr(gp.quicksum(
      state_bit[row, state]
      if fixed_labels[row][selected] & (1 << (state_count - 1 - state))
      else 1 - state_bit[row, state]
      for row, selected in record for state in range(state_count)
    ) <= state_count * len(record) - 1)
  imported_free_records = _read_free_state_cuts(
    free_state_cuts, exponent, state_count,
  )
  for record in imported_free_records:
    master.addConstr(gp.quicksum(
      state_bit[row, state]
      if word & (1 << (state_count - 1 - state))
      else 1 - state_bit[row, state]
      for row, word in record for state in range(state_count)
    ) <= state_count * len(record) - 1)

  # Exact known decoder warm start; it is deliberately not assumed QUBO-feasible.
  offset.Start = warm["offset"]
  for bit, value in enumerate(warm["input_weights"]):
    input_weights[bit].Start = value
  for state, value in enumerate(warm["state_weights"]):
    state_weights[state].Start = value
  for row, word in enumerate(warm["words"]):
    represented = warm["offset"]
    for bit in range(input_count):
      represented += ((packed[row] >> (input_count - 1 - bit)) & 1) * warm["input_weights"][bit]
    for state in range(state_count):
      value = (word >> (state_count - 1 - state)) & 1
      state_bit[row, state].Start = value
      weighted[row, state].Start = value * warm["state_weights"][state]
    carry[row].Start = (represented + sum(
      ((word >> (state_count - 1 - state)) & 1) * warm["state_weights"][state]
      for state in range(state_count)
    ) - targets[row]) // modulus

  cuts = []
  result = None
  last_decoder = None
  termination = "time/iteration bound"
  oracle_seconds = 0.0
  master_seconds = 0.0
  for _iteration in range(maximum_iterations):
    remaining = deadline - time.monotonic()
    if remaining <= 0:
      break
    master.Params.TimeLimit = remaining
    before = time.monotonic()
    master.optimize()
    master_seconds += time.monotonic() - before
    if not master.SolCount:
      termination = ("decoder master infeasible"
                     if master.Status == GRB.INFEASIBLE else "master unknown")
      break
    words = tuple(sum(
      int(round(state_bit[row, state].X))
      << (state_count - 1 - state)
      for state in range(state_count)
    ) for row in range(row_count))
    last_decoder = {
      "offset": int(round(offset.X)),
      "input_weights": [int(round(input_weights[i].X))
                        for i in range(input_count)],
      "state_weights": [int(round(state_weights[i].X))
                        for i in range(state_count)],
      "state_words": list(words),
    }
    before = time.monotonic()
    status, coefficients, core = _oracle(
      bits, features, packed, packed_to_row, words, state_count,
      deadline - time.monotonic(),
    )
    oracle_seconds += time.monotonic() - before
    if status == "unknown":
      termination = "oracle unknown"
      break
    if status == "sat":
      margins = _margins(packed, words, state_count)
      energies = np.asarray(features @ np.asarray(coefficients)).reshape(-1)
      if np.any(energies < margins) or any(
          energies[(packed[row] << state_count) | words[row]] != 0
          for row in range(row_count)):
        raise AssertionError("separator failed exhaustive integer audit")
      decoder = {
        "offset": int(round(offset.X)),
        "input_weights": [int(round(input_weights[i].X))
                          for i in range(input_count)],
        "state_weights": [int(round(state_weights[i].X))
                          for i in range(state_count)],
        "state_words": list(words),
      }
      result = {
        "decoder": decoder,
        "coefficients": list(coefficients),
        "maximum_absolute_coefficient": max(map(abs, coefficients)),
        "nnz": sum(value != 0 for value in coefficients),
        "total_radix_variables": 2 * input_count + state_count,
      }
      termination = "verified free-state decoder and separator found"
      break
    original_core = core
    shrink_deadline = min(deadline, time.monotonic() + shrink_seconds)
    core = _shrink(
      features, packed, words, state_count, core, shrink_deadline,
    )
    if not _partial_infeasible(
        features, packed, words, state_count, core):
      core = original_core
    master.addConstr(gp.quicksum(
      state_bit[row, state]
      if words[row] & (1 << (state_count - 1 - state))
      else 1 - state_bit[row, state]
      for row in core for state in range(state_count)
    ) <= state_count * len(core) - 1)
    cuts.append({"rows": list(core), "words": [words[row] for row in core]})
    master.update()

  master.dispose()
  return {
    "format": "cryptoqubo.dyadic-free-state-decoder-benders.v1",
    "status": "sat" if result else (
      "infeasible" if termination == "decoder master infeasible" else "unknown"
    ),
    "verified": result is not None,
    "exponent": exponent,
    "state_count": state_count,
    "fixed_state_weights": list(fixed_state_weights),
    "fixed_input_weights": list(fixed_input_weights),
    "imported_fixed_compact_cuts": len(imported_compact),
    "imported_fixed_orbit_cuts": len(imported_records),
    "imported_fixed_relation_automorphisms": imported_automorphisms,
    "imported_free_state_cuts": len(imported_free_records),
    "state_weight_quantum": state_weight_quantum,
    "total_radix_variables": 2 * input_count + state_count,
    "candidates": len(cuts) + int(result is not None),
    "cuts": cuts,
    "core_size_min": min((len(cut["rows"]) for cut in cuts), default=None),
    "core_size_max": max((len(cut["rows"]) for cut in cuts), default=None),
    "core_size_mean": (sum(len(cut["rows"]) for cut in cuts) / len(cuts)
                       if cuts else None),
    "oracle_seconds": oracle_seconds,
    "master_seconds": master_seconds,
    "elapsed_seconds": time.monotonic() - started,
    "termination": termination,
    "last_decoder": last_decoder,
    "result": result,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--exponent", type=int, default=10)
  parser.add_argument("--state-count", type=int, default=5)
  parser.add_argument("--timeout", type=float, default=600.0)
  parser.add_argument("--maximum-iterations", type=int, default=1000)
  parser.add_argument("--threads", type=int, default=2)
  parser.add_argument("--seed", type=int, default=20260818)
  parser.add_argument("--shrink-seconds", type=float, default=10.0)
  parser.add_argument("--fixed-state-weights", default="")
  parser.add_argument("--fixed-input-weights", default="")
  parser.add_argument("--verbose", action="store_true")
  parser.add_argument("--import-fixed-transversal-cut", type=Path,
                      action="append", default=[])
  parser.add_argument("--import-free-state-cut", type=Path,
                      action="append", default=[])
  parser.add_argument("--state-weight-quantum", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(
    args.exponent, args.state_count, args.timeout, args.maximum_iterations,
    args.threads, args.seed, args.shrink_seconds,
    tuple(map(int, args.fixed_state_weights.split(",")))
    if args.fixed_state_weights else (),
    tuple(map(int, args.fixed_input_weights.split(",")))
    if args.fixed_input_weights else (),
    args.verbose,
    tuple(args.import_fixed_transversal_cut),
    tuple(args.import_free_state_cut),
    args.state_weight_quantum,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "verified", "total_radix_variables", "candidates",
    "core_size_min", "core_size_mean", "termination", "elapsed_seconds",
  )}))


if __name__ == "__main__":
  main()

#!/usr/bin/env python3
"""Farkas-Benders solver for the five-state dyadic transversal."""

from __future__ import annotations

import argparse
from fractions import Fraction
from functools import lru_cache
import json
from math import gcd, lcm
from pathlib import Path
import random
import sys
import time

import numpy as np
from scipy import sparse
from scipy.optimize import linprog


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import qubo_features  # noqa: E402
from scripts.derive_dyadic_compact_state_lift import (  # noqa: E402
  solve_modular_affine_weights,
)
from scripts.derive_dyadic_quadratic_gate_lift import Signal  # noqa: E402
from scripts.search_dyadic_majority_cut_rewrites import (  # noqa: E402
  _build_verified_source,
)


def _integerize(values, maximum_denominator=1_000_000):
  values = [Fraction(float(value)).limit_denominator(maximum_denominator)
            for value in values]
  denominator = 1
  for value in values:
    denominator = lcm(denominator, value.denominator)
  result = [value.numerator * (denominator // value.denominator)
            for value in values]
  divisor = 0
  for value in result:
    divisor = gcd(divisor, abs(value))
  return tuple(value // divisor for value in result)


def _setup():
  _e, _o, source = _build_verified_source(10)
  inputs = tuple(signal for signal in source if signal.kind == "input")
  columns = tuple(source[index].column for index in (6, 8, 10, 11)) + (
    source[13].column ^ source[14].column,
  )
  outputs = tuple(Signal(f"s{i}", column, 0, "state")
                  for i, column in enumerate(columns))
  decoder = solve_modular_affine_weights(10, [*inputs, *outputs])
  if decoder is None:
    raise AssertionError("five-state decoder disappeared")
  offset, weights = decoder
  input_count, output_count = len(inputs), len(outputs)
  width = input_count + output_count
  cube = np.arange(1 << width, dtype=np.uint32)
  bits = ((cube[:, None] >> np.arange(
    width - 1, -1, -1, dtype=np.uint32,
  )) & 1).astype(np.int8)
  feature_columns = [np.ones(len(bits), dtype=np.int8)]
  feature_columns.extend(bits[:, index] for index in range(width))
  feature_columns.extend(bits[:, first] * bits[:, second]
                         for first in range(width)
                         for second in range(first + 1, width))
  features = sparse.csr_matrix(np.column_stack(feature_columns))
  margins = np.empty(len(bits), dtype=np.float64)
  labels = []
  inherited_choices = []
  packed_inputs = []
  for row in range(1 << input_count):
    input_bits = tuple((signal.column >> row) & 1 for signal in inputs)
    packed = sum(bit << (input_count - 1 - index)
                 for index, bit in enumerate(input_bits))
    packed_inputs.append(packed)
    target = pow(1 + 2 * row, -1, 1 << 10)
    valid = []
    for label in range(1 << output_count):
      output_bits = tuple((label >> (output_count - 1 - index)) & 1
                          for index in range(output_count))
      represented = (offset + sum(bit * weight for bit, weight in zip(
        (*input_bits, *output_bits), weights,
      ))) % (1 << 10)
      margins[(packed << output_count) | label] = int(represented != target)
      if represented == target:
        valid.append(label)
    if len(valid) != 2:
      raise AssertionError("expected two valid labels")
    labels.append(tuple(valid))
    inherited = sum(((column >> row) & 1) << (output_count - 1 - index)
                    for index, column in enumerate(columns))
    inherited_choices.append(int(inherited == valid[1]))
  return (source, offset, weights, bits, features, margins,
          tuple(labels), tuple(inherited_choices), tuple(packed_inputs))


def _oracle(
    bits, features, margins, labels, packed, choices, timeout,
    selected_rows=None,
):
  import gurobipy as gp
  from gurobipy import GRB
  model = gp.Model("five-state-transversal-oracle")
  model.Params.OutputFlag = 0
  model.Params.Threads = 1
  model.Params.TimeLimit = max(0.01, timeout)
  model.Params.DualReductions = 0
  model.Params.InfUnbdInfo = 1
  q = model.addMVar(features.shape[1], lb=-GRB.INFINITY, name="q")
  model.addMConstr(features, q, GRB.GREATER_EQUAL, margins)
  selected = []
  semantic_rows = (
    tuple(range(len(choices)))
    if selected_rows is None else tuple(selected_rows)
  )
  for row in semantic_rows:
    choice = choices[row]
    index = (packed[row] << 5) | labels[row][choice]
    raw = qubo_features(tuple(map(int, bits[index])))
    selected.append(model.addConstr(gp.quicksum(
      value * q[position] for position, value in enumerate(raw) if value
    ) == 0, name=f"selected_{row}"))
  model.setObjective(0.0)
  model.optimize()
  if model.SolCount:
    coefficients = _integerize(q.X)
    model.dispose()
    return "sat", coefficients, ()
  if model.Status != GRB.INFEASIBLE:
    model.dispose()
    return "unknown", None, ()
  core = tuple(semantic_rows[position]
               for position, constraint in enumerate(selected)
               if abs(float(constraint.FarkasDual)) > 1e-9)
  model.dispose()
  if not core:
    core = semantic_rows
  # Validate the partial choice independently before pruning it.
  equality = []
  for row in core:
    index = (packed[row] << 5) | labels[row][choices[row]]
    equality.append(qubo_features(tuple(map(int, bits[index]))))
  check = linprog(
    np.zeros(features.shape[1]), A_ub=-features, b_ub=-margins,
    A_eq=sparse.csr_matrix(np.asarray(equality, dtype=float)),
    b_eq=np.zeros(len(core)), bounds=[(None, None)] * features.shape[1],
    method="highs",
  )
  if check.status != 2:
    core = semantic_rows
  return "infeasible", None, core


def _scipy_partial_infeasible(
    features, margins, labels, packed, choices, rows,
):
  equality = features[
    [(packed[row] << 5) | labels[row][choices[row]] for row in rows]
  ]
  solved = linprog(
    np.zeros(features.shape[1]), A_ub=-features, b_ub=-margins,
    A_eq=equality, b_eq=np.zeros(len(rows)),
    bounds=[(None, None)] * features.shape[1], method="highs",
  )
  return solved.status == 2


def _greedy_shrink_core(features, margins, labels, packed, choices, core):
  rows = list(core)
  changed = True
  while changed:
    changed = False
    for position in range(len(rows) - 1, -1, -1):
      trial = rows[:position] + rows[position + 1:]
      if _scipy_partial_infeasible(
        features, margins, labels, packed, choices, trial,
      ):
        rows = trial
        changed = True
  return tuple(rows)


def _read_imported_cuts(paths, *, row_count=512):
  """Read and validate persistent transversal no-goods."""
  records = []
  seen = set()
  expanded_paths = []
  for raw_path in paths:
    path = Path(raw_path)
    expanded_paths.extend(sorted(path.glob("*.json")) if path.is_dir() else [path])
  for path in expanded_paths:
    payload = json.loads(Path(path).read_text(encoding="utf-8"))
    if payload.get("format") != (
      "cryptoqubo.dyadic-five-state-transversal-benders.v1"
    ):
      raise ValueError(f"incompatible cut record: {path}")
    if int(payload.get("variables", -1)) != 23:
      raise ValueError(f"cut record has the wrong variable count: {path}")
    for record in payload.get("cuts", ()):
      rows = tuple(map(int, record["rows"]))
      choices = tuple(map(int, record["choices"]))
      if not rows or len(rows) != len(choices):
        raise ValueError(f"malformed cut in {path}")
      if len(set(rows)) != len(rows):
        raise ValueError(f"duplicate row in cut from {path}")
      if any(row < 0 or row >= row_count for row in rows):
        raise ValueError(f"row outside the transversal in {path}")
      if any(choice not in (0, 1) for choice in choices):
        raise ValueError(f"non-Boolean choice in cut from {path}")
      canonical = tuple(sorted(zip(rows, choices)))
      if canonical not in seen:
        seen.add(canonical)
        records.append(canonical)
  return tuple(records)


def _label_pair_groups(labels):
  """Rows with the same unordered decoder-label pair."""
  groups = {}
  for row, pair in enumerate(labels):
    groups.setdefault(tuple(pair), []).append(row)
  return tuple((pair, tuple(rows)) for pair, rows in sorted(groups.items()))


def _expand_invariant_input_orbits(records, labels):
  """Apply every input-bit flip that leaves all valid label pairs fixed.

  This is sound for the present unbounded-coefficient separator: complementing
  an input coordinate preserves quadratic degree, and a fixed valid-label set
  makes the complete semantic relation invariant under the same flip.
  """
  row_count = len(labels)
  invariant_masks = tuple(
    1 << bit for bit in range((row_count - 1).bit_length())
    if all(labels[row] == labels[row ^ (1 << bit)]
           for row in range(row_count))
  )
  deltas = [0]
  for mask in invariant_masks:
    deltas += [delta ^ mask for delta in tuple(deltas)]
  expanded = set()
  for record in records:
    for delta in deltas:
      expanded.add(tuple(sorted(
        (row ^ delta, selected) for row, selected in record
      )))
  return tuple(sorted(expanded)), invariant_masks


def _expand_affine_partner_orbit(records, labels):
  """Add global endpoint swaps when the label-partner map is affine."""
  partner = {}
  for first, second in set(labels):
    if first in partner and partner[first] != second:
      return tuple(records), False
    if second in partner and partner[second] != first:
      return tuple(records), False
    partner[first] = second
    partner[second] = first
  size = 1 << max(1, max(partner).bit_length())
  if set(partner) != set(range(size)):
    return tuple(records), False
  offset = partner[0]
  if any(
      partner[x] ^ partner[y] ^ partner[x ^ y] ^ offset
      for x in range(size) for y in range(size)
  ):
    return tuple(records), False
  expanded = set(records)
  expanded.update(tuple(sorted(
    (row, 1 - selected) for row, selected in record
  )) for record in records)
  return tuple(sorted(expanded)), True


@lru_cache(maxsize=None)
def _relation_affine_automorphisms(labels):
  """Discover all input translations with affine output-label actions."""
  labels = tuple(tuple(pair) for pair in labels)
  pairs = tuple(sorted(set(labels)))
  label_size = 1 << max(1, max(max(pair) for pair in pairs).bit_length())
  pair_maps = {}
  for delta in range(len(labels)):
    mapping = {}
    for row, source_pair in enumerate(labels):
      target_pair = labels[row ^ delta]
      previous = mapping.get(source_pair)
      if previous is not None and previous != target_pair:
        break
      mapping[source_pair] = target_pair
    else:
      key = tuple(mapping[pair] for pair in pairs)
      pair_maps.setdefault(key, []).append(delta)

  transforms = set()
  for target_pairs, deltas in pair_maps.items():
    affine_maps = []
    for orientation in range(1 << len(pairs)):
      mapping = {}
      for index, (source_pair, target_pair) in enumerate(zip(
        pairs, target_pairs,
      )):
        first, second = target_pair
        if orientation & (1 << index):
          first, second = second, first
        mapping[source_pair[0]] = first
        mapping[source_pair[1]] = second
      if set(mapping) != set(range(label_size)):
        continue
      offset = mapping[0]
      basis = tuple(mapping[1 << bit] ^ offset
                    for bit in range((label_size - 1).bit_length()))
      if any(
        mapping[value] != (offset ^ _xor_selected_basis(value, basis))
        for value in range(label_size)
      ):
        continue
      for delta in deltas:
        flips = []
        for row, source_pair in enumerate(labels):
          target_pair = labels[row ^ delta]
          mapped_first = mapping[source_pair[0]]
          if mapped_first not in target_pair:
            raise AssertionError("affine label action left the target pair")
          flips.append(int(mapped_first == target_pair[1]))
        transforms.add((delta, tuple(flips)))
  return tuple(sorted(transforms))


def _xor_selected_basis(value, basis):
  result = 0
  for bit, vector in enumerate(basis):
    if value & (1 << bit):
      result ^= vector
  return result


def _expand_full_relation_affine_orbit(records, labels):
  transforms = _relation_affine_automorphisms(tuple(labels))
  expanded = set()
  for record in records:
    for delta, flips in transforms:
      expanded.add(tuple(sorted(
        (row ^ delta, selected ^ flips[row])
        for row, selected in record
      )))
  return tuple(sorted(expanded)), len(transforms)


def _project_cut_to_groups(record, groups):
  """Project a row no-good to group choices; None means tautological."""
  row_to_group = {
    row: (group_index, rows[0])
    for group_index, (_pair, rows) in enumerate(groups)
    for row in rows
  }
  selected_by_group = {}
  anchor_by_group = {}
  for row, selected in record:
    group_index, anchor = row_to_group[row]
    previous = selected_by_group.get(group_index)
    if previous is not None and previous != selected:
      return None
    selected_by_group[group_index] = selected
    anchor_by_group[group_index] = anchor
  return tuple(
    (anchor_by_group[group_index], selected_by_group[group_index])
    for group_index in sorted(selected_by_group)
  )


def search(args):
  import gurobipy as gp
  from gurobipy import GRB
  started = time.monotonic()
  source, offset, weights, bits, features, margins, labels, inherited, packed = _setup()
  master = gp.Model("five-state-transversal-master")
  master.Params.OutputFlag = 0
  master.Params.Threads = args.threads
  master.Params.Seed = args.seed
  choice = master.addVars(512, vtype=GRB.BINARY, name="choice")
  for row, value in enumerate(inherited):
    choice[row].Start = value
  groups = _label_pair_groups(labels)
  if args.group_by_label_pair:
    for group_index, (_pair, rows) in enumerate(groups):
      anchor = rows[0]
      for row in rows[1:]:
        master.addConstr(
          choice[row] == choice[anchor],
          name=f"label_pair_group_{group_index}_{row}",
        )
  if args.random_objective:
    generator = random.Random(args.seed)
    master.setObjective(gp.quicksum(
      generator.randint(-1_000_000, 1_000_000) * choice[row]
      for row in range(512)
    ))
  else:
    master.setObjective(0.0)
  imported_records = _read_imported_cuts(args.import_cuts)
  relation_automorphisms = 0
  if args.full_relation_affine_orbit_cuts:
    imported_records, relation_automorphisms = (
      _expand_full_relation_affine_orbit(imported_records, labels)
    )
  invariant_masks = ()
  if args.invariant_input_orbit_cuts:
    imported_records, invariant_masks = _expand_invariant_input_orbits(
      imported_records, labels,
    )
  affine_partner_orbit = False
  if args.affine_partner_orbit_cuts:
    imported_records, affine_partner_orbit = _expand_affine_partner_orbit(
      imported_records, labels,
    )
    if not affine_partner_orbit:
      raise ValueError("the label-partner map is not an affine automorphism")
  imported_effective = 0
  for number, record in enumerate(imported_records):
    effective = (
      _project_cut_to_groups(record, groups)
      if args.group_by_label_pair else record
    )
    if effective is None:
      continue
    master.addConstr(gp.quicksum(
      choice[row] if selected else 1 - choice[row]
      for row, selected in effective
    ) <= len(effective) - 1, name=f"imported_cut_{number}")
    imported_effective += 1
  cut_records = []
  new_effective_cuts = 0
  core_sizes = []
  shrink_rejections = 0
  candidates = 0
  result = None
  termination = "time/iteration bound"
  oracle_seconds = 0.0
  for iteration in range(1, args.maximum_iterations + 1):
    remaining = args.timeout - (time.monotonic() - started)
    if remaining <= 0:
      break
    master.Params.TimeLimit = remaining
    master.optimize()
    if not master.SolCount:
      termination = "master infeasible" if master.Status == GRB.INFEASIBLE else "master unknown"
      break
    choices = tuple(int(round(choice[row].X)) for row in range(512))
    candidates += 1
    oracle_start = time.monotonic()
    status, coefficients, core = _oracle(
      bits, features, margins, labels, packed, choices,
      args.timeout - (time.monotonic() - started),
    )
    oracle_seconds += time.monotonic() - oracle_start
    if status == "unknown":
      termination = "oracle unknown"
      break
    if status == "sat":
      # Complete exact verification.
      for index, row_bits in enumerate(bits):
        energy = sum(c * f for c, f in zip(
          coefficients, qubo_features(tuple(map(int, row_bits))),
        ))
        if energy < int(margins[index]):
          raise AssertionError("complete-cube margin failure")
      for row, selected in enumerate(choices):
        index = (packed[row] << 5) | labels[row][selected]
        if sum(c * f for c, f in zip(
          coefficients, qubo_features(tuple(map(int, bits[index]))),
        )) != 0:
          raise AssertionError("selected label is not zero")
      result = {
        "selected_labels": [labels[row][selected]
                            for row, selected in enumerate(choices)],
        "coefficients": list(coefficients),
        "maximum_absolute_coefficient": max(map(abs, coefficients)),
        "nnz": sum(value != 0 for value in coefficients),
      }
      termination = "verified 23-variable transversal found"
      break
    if args.shrink_new_cuts:
      original_core = core
      shrunk_core = _greedy_shrink_core(
        features, margins, labels, packed, choices, core,
      )
      confirmed, _q, _confirm_core = _oracle(
        bits, features, margins, labels, packed, choices,
        args.timeout - (time.monotonic() - started),
        selected_rows=shrunk_core,
      )
      if confirmed == "infeasible":
        core = shrunk_core
      else:
        # A floating HiGHS deletion decision can occasionally be too
        # aggressive.  The original Gurobi/Farkas core remains valid.
        core = original_core
        shrink_rejections += 1
    core_sizes.append(len(core))
    cut_records.append({"rows": list(core),
                        "choices": [choices[row] for row in core]})
    effective_records = (tuple((row, choices[row]) for row in core),)
    if args.full_relation_affine_orbit_cuts:
      effective_records, _automorphisms = _expand_full_relation_affine_orbit(
        effective_records, labels,
      )
    if args.invariant_input_orbit_cuts:
      effective_records, _masks = _expand_invariant_input_orbits(
        effective_records, labels,
      )
    if args.affine_partner_orbit_cuts:
      effective_records, partner_ok = _expand_affine_partner_orbit(
        effective_records, labels,
      )
      if not partner_ok:
        raise AssertionError("the affine partner automorphism disappeared")
    for effective in effective_records:
      if args.group_by_label_pair:
        effective = _project_cut_to_groups(effective, groups)
        if effective is None:
          continue
      master.addConstr(gp.quicksum(
        choice[row] if selected else 1 - choice[row]
        for row, selected in effective
      ) <= len(effective) - 1)
      new_effective_cuts += 1
    master.update()
  master.dispose()
  return {
    "format": "cryptoqubo.dyadic-five-state-transversal-benders.v1",
    "status": "sat" if result else (
      "infeasible" if termination == "master infeasible" else "unknown"
    ),
    "verified": result is not None,
    "variables": 23, "decoder_offset": offset,
    "decoder_weights": list(weights), "candidates": candidates,
    "imported_cuts": len(imported_records),
    "imported_effective_cuts": imported_effective,
    "invariant_input_orbit_masks": list(invariant_masks),
    "affine_partner_orbit": affine_partner_orbit,
    "relation_affine_automorphisms": relation_automorphisms,
    "new_effective_cuts": new_effective_cuts,
    "shrink_rejections": shrink_rejections,
    "group_by_label_pair": bool(args.group_by_label_pair),
    "random_objective": bool(args.random_objective),
    "label_pair_groups": len(groups),
    "cuts": cut_records, "core_size_min": min(core_sizes) if core_sizes else None,
    "core_size_max": max(core_sizes) if core_sizes else None,
    "core_size_mean": sum(core_sizes)/len(core_sizes) if core_sizes else None,
    "oracle_seconds": oracle_seconds, "elapsed_seconds": time.monotonic()-started,
    "termination": termination, "result": result,
  }


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--timeout", type=float, default=600)
  parser.add_argument("--maximum-iterations", type=int, default=1000)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--seed", type=int, default=20260818)
  parser.add_argument("--import-cuts", type=Path, action="append", default=[])
  parser.add_argument("--group-by-label-pair", action="store_true")
  parser.add_argument("--shrink-new-cuts", action="store_true")
  parser.add_argument("--random-objective", action="store_true")
  parser.add_argument("--invariant-input-orbit-cuts", action="store_true")
  parser.add_argument("--affine-partner-orbit-cuts", action="store_true")
  parser.add_argument("--full-relation-affine-orbit-cuts", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(args)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "verified", "variables", "candidates", "core_size_min",
    "elapsed_seconds", "termination",
  )}))


if __name__ == "__main__":
  main()

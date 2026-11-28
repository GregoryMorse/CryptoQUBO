#!/usr/bin/env python3
"""Jointly synthesize a small latent state of a quotient modular leaf."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import itertools
import json
from pathlib import Path
import sys
from time import monotonic

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import synthesize_fixed_witness_qubo


def _bounded_weights(maximum: int) -> tuple[int, ...]:
  if maximum <= 0:
    return ()
  width = maximum.bit_length()
  prefix = tuple(1 << bit for bit in range(width - 1))
  return prefix + (maximum - sum(prefix),)


def _encode(value: int, weights: tuple[int, ...]) -> tuple[int, ...]:
  if not weights:
    return ()
  prefix = sum(weights[:-1])
  final = int(value > prefix)
  remainder = value - final * weights[-1]
  bits = tuple((remainder >> bit) & 1
               for bit in range(len(weights) - 1)) + (final,)
  if sum(bit * weight for bit, weight in zip(bits, weights)) != value:
    raise AssertionError("bounded quotient encoding failed")
  return bits


def _encodings(value: int, weights: tuple[int, ...]) -> tuple[tuple[int, ...], ...]:
  """Return every raw radix word representing ``value``."""

  return tuple(
    tuple((mask >> bit) & 1 for bit in range(len(weights)))
    for mask in range(1 << len(weights))
    if sum(
      weight for bit, weight in enumerate(weights) if (mask >> bit) & 1
    ) == value
  )


def _parse_basis(value: str) -> tuple[int, ...]:
  try:
    basis = tuple(int(item.strip()) for item in value.split(","))
  except ValueError as error:
    raise argparse.ArgumentTypeError("basis weights must be integers") from error
  if not basis or any(weight <= 0 for weight in basis):
    raise argparse.ArgumentTypeError("basis weights must be positive")
  return basis


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--threads", type=int, default=32)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument(
    "--state-bits", type=int, default=2,
    help="number of jointly synthesized Boolean state coordinates (default: 2)",
  )
  parser.add_argument("--time-limit", type=float, default=7200.0)
  parser.add_argument("--coefficient-bound", type=float, default=1_000_000.0)
  parser.add_argument("--initial-rows", type=int, default=8192)
  parser.add_argument("--separation-batch", type=int, default=32768)
  parser.add_argument("--recovery-time-limit", type=float, default=1800.0)
  parser.add_argument(
    "--state-start-source", type=Path,
    help="exact trade or leaf artifact providing (x,y,state) warm starts",
  )
  parser.add_argument(
    "--quotient-basis", type=_parse_basis,
    help=(
      "comma-separated quotient weights; satisfying rows may choose any "
      "subset representation of their quotient"
    ),
  )
  parser.add_argument(
    "--quotient-offset", type=int, default=0,
    help="represent quotient q by subset sum q+offset (default: 0)",
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  if args.state_bits < 0:
    parser.error("--state-bits must be nonnegative")

  import gurobipy as gp

  modulus = int(args.modulus)
  target = int(args.target) % modulus
  width = (modulus - 1).bit_length()
  input_count = 2 * width
  quotient_weights = (
    _bounded_weights(max(0, modulus - 2))
    if args.quotient_basis is None else tuple(args.quotient_basis)
  )
  quotient_offset = int(args.quotient_offset)
  if quotient_offset and args.quotient_basis is None:
    parser.error("--quotient-offset requires --quotient-basis")
  if quotient_offset < 0:
    parser.error("--quotient-offset must be nonnegative after sign normalization")
  missing_quotients = tuple(
    value for value in range(max(0, modulus - 2) + 1)
    if not _encodings(value + quotient_offset, quotient_weights)
  )
  if missing_quotients:
    parser.error(
      "--quotient-basis does not represent quotient values "
      + ",".join(map(str, missing_quotients))
    )
  quotient_count = len(quotient_weights)
  visible_count = input_count + quotient_count
  visible_rows = 1 << visible_count
  raw = np.arange(visible_rows, dtype=np.uint32)
  shifts = np.arange(visible_count - 1, -1, -1, dtype=np.uint32)
  bits = ((raw[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  input_bits = bits[:, :input_count]
  powers = np.asarray(tuple(1 << bit for bit in range(width)), dtype=np.int64)
  first = input_bits[:, :width] @ powers
  second = input_bits[:, width:] @ powers
  in_range = (first < modulus) & (second < modulus)
  relation = in_range & (first * second % modulus == target)
  margins = (in_range & ~relation).astype(np.float64)

  feature_columns = [np.ones(visible_rows, dtype=np.int8)]
  feature_columns.extend(bits[:, index] for index in range(visible_count))
  feature_columns.extend(
    bits[:, first_index] * bits[:, second_index]
    for first_index in range(visible_count)
    for second_index in range(first_index + 1, visible_count)
  )
  quadratic_features = np.column_stack(feature_columns)
  affine_features = np.column_stack((
    np.ones(visible_rows, dtype=np.int8), bits
  ))

  selected_inputs = np.flatnonzero(relation[::1 << quotient_count])
  selected_row_domains = []
  quotient_word_domains = []
  valid_pairs = []
  valid_quotients = []
  for input_index in selected_inputs:
    row = input_bits[input_index << quotient_count]
    left = int(row[:width] @ powers)
    right = int(row[width:] @ powers)
    quotient = (left * right - target) // modulus
    quotient_words = (
      _encodings(quotient + quotient_offset, quotient_weights)
      if args.quotient_basis is not None
      else (_encode(quotient, quotient_weights),)
    )
    quotient_word_domains.append(quotient_words)
    selected_row_domains.append(tuple(
      (int(input_index) << quotient_count)
      | (int("".join(map(str, word)), 2) if word else 0)
      for word in quotient_words
    ))
    valid_pairs.append((left, right))
    valid_quotients.append(quotient)

  model = gp.Model("modular-quotient-four-color")
  model.Params.OutputFlag = 0
  model.Params.Threads = int(args.threads)
  model.Params.Seed = int(args.seed)
  model.Params.MIPFocus = 1
  bound = float(args.coefficient_bound)
  q0 = model.addMVar(
    quadratic_features.shape[1], lb=-bound, ub=bound, name="q0"
  )
  state_bits = int(args.state_bits)
  state_count = 1 << state_bits
  affine_state = tuple(
    model.addMVar(
      affine_features.shape[1], lb=-bound, ub=bound,
      name=f"affine_state_{index}",
    )
    for index in range(state_bits)
  )
  state_pairs = tuple(
    (first_index, second_index,
     model.addVar(
       lb=-bound, ub=bound,
       name=f"state_pair_{first_index}_{second_index}",
     ))
    for first_index in range(state_bits)
    for second_index in range(first_index + 1, state_bits)
  )
  choice_keys = tuple(
    (pair_index, representation, color)
    for pair_index, domain in enumerate(selected_row_domains)
    for representation in range(len(domain))
    for color in range(state_count)
  )
  choices = model.addVars(choice_keys, vtype=gp.GRB.BINARY, name="choice")
  for pair_index, domain in enumerate(selected_row_domains):
    model.addConstr(gp.quicksum(
      choices[pair_index, representation, color]
      for representation in range(len(domain))
      for color in range(state_count)
    ) == 1)
  model.addConstr(gp.quicksum(
    choices[0, representation, 0]
    for representation in range(len(selected_row_domains[0]))
  ) == 1)
  rng = np.random.default_rng(int(args.seed))
  starting_labels = rng.integers(0, state_count, size=len(selected_row_domains))
  starting_representations = np.zeros(len(selected_row_domains), dtype=int)
  if args.state_start_source is not None:
    source = json.loads(args.state_start_source.read_text(encoding="utf-8"))
    if "first_witnesses" in source:
      source = source["first_witnesses"].get(str(state_bits))
      if source is None:
        raise ValueError("radix artifact has no witness at requested state width")
      if tuple(source["basis"]) != quotient_weights:
        raise ValueError("radix artifact witness uses a different quotient basis")
      if int(source.get("subset_offset", 0)) != quotient_offset:
        raise ValueError("radix artifact witness uses a different quotient offset")
    if "records" in source:
      source = next(
        record for record in source["records"]
        if int(record["modulus"]) == modulus
      )
    raw_witnesses = source.get(
      "state_witnesses",
      source.get("color_witnesses", source.get("representations")),
    )
    if raw_witnesses is None:
      raise ValueError("state start source contains no state witnesses")
    start_by_pair = {}
    start_mask_by_pair = {}
    for item in raw_witnesses:
      if isinstance(item, dict):
        pair = int(item["x"]), int(item["y"])
        state = int(item["state"])
        if "mask" in item:
          start_mask_by_pair[pair] = int(item["mask"])
      else:
        pair = int(item[0]), int(item[1])
        state = int(item[2])
      if not 0 <= state < state_count:
        raise ValueError("state start uses more bits than requested")
      start_by_pair[pair] = state
    starting_labels = np.asarray(
      [start_by_pair.get(pair, 0) for pair in valid_pairs], dtype=int
    )
    for pair_index, pair in enumerate(valid_pairs):
      if pair not in start_mask_by_pair:
        continue
      mask = start_mask_by_pair[pair]
      word = tuple(
        (mask >> bit) & 1 for bit in range(quotient_count)
      )
      words = quotient_word_domains[pair_index]
      if word not in words:
        raise ValueError("warm-start radix word does not encode its quotient")
      starting_representations[pair_index] = words.index(word)
  starting_labels[0] = 0
  for key, variable in choices.items():
    pair_index, representation, color = key
    variable.Start = float(
      representation == starting_representations[pair_index]
      and color == starting_labels[pair_index]
    )

  def layer_expression(row: int, color: int):
    expression = quadratic_features[row].astype(float) @ q0
    color_bits = tuple(
      (color >> (state_bits - 1 - index)) & 1
      for index in range(state_bits)
    )
    for bit, affine in zip(color_bits, affine_state):
      if bit:
        expression += affine_features[row].astype(float) @ affine
    for first_index, second_index, coefficient in state_pairs:
      if color_bits[first_index] and color_bits[second_index]:
        expression += coefficient
    return expression

  for pair_index, domain in enumerate(selected_row_domains):
    for representation, row in enumerate(domain):
      for color in range(state_count):
        model.addGenConstrIndicator(
          choices[pair_index, representation, color], True,
          layer_expression(int(row), color), gp.GRB.EQUAL, 0.0,
        )
  model.setObjective(0.0)
  active: set[int] = set()

  def add_rows(rows) -> None:
    chosen = np.asarray(
      [int(row) for row in rows if int(row) not in active], dtype=np.int64
    )
    if not chosen.size:
      return
    base = quadratic_features[chosen].astype(float) @ q0
    for color in range(state_count):
      expression = base
      color_bits = tuple(
        (color >> (state_bits - 1 - index)) & 1
        for index in range(state_bits)
      )
      for bit, affine in zip(color_bits, affine_state):
        if bit:
          expression = expression + affine_features[chosen].astype(float) @ affine
      for first_index, second_index, coefficient in state_pairs:
        if color_bits[first_index] and color_bits[second_index]:
          expression = expression + coefficient
      model.addConstr(expression >= margins[chosen])
    active.update(map(int, chosen))

  stride = max(1, visible_rows // max(1, int(args.initial_rows)))
  add_rows(range(0, visible_rows, stride))
  add_rows(row for domain in selected_row_domains for row in domain)
  deadline = monotonic() + float(args.time_limit)
  status = "unknown"
  chosen_colors = None
  chosen_representations = None
  iterations = 0
  while monotonic() < deadline:
    iterations += 1
    model.Params.TimeLimit = max(0.01, deadline - monotonic())
    model.optimize()
    print(json.dumps({
      "event": "master_iteration",
      "iteration": iterations,
      "solver_status": int(model.Status),
      "solutions": int(model.SolCount),
      "active_rows": len(active),
    }), flush=True)
    if model.SolCount == 0:
      status = "infeasible" if model.Status == gp.GRB.INFEASIBLE else "unknown"
      break
    base = quadratic_features @ q0.X
    affine_values = tuple(
      affine_features @ affine.X for affine in affine_state
    )
    energies = []
    for color in range(state_count):
      energy = base.copy()
      color_bits = tuple(
        (color >> (state_bits - 1 - index)) & 1
        for index in range(state_bits)
      )
      for bit, values in zip(color_bits, affine_values):
        if bit:
          energy += values
      for first_index, second_index, coefficient in state_pairs:
        if color_bits[first_index] and color_bits[second_index]:
          energy += float(coefficient.X)
      energies.append(energy)
    deficits = np.maximum.reduce(tuple(margins - energy for energy in energies))
    violating = np.flatnonzero(deficits > 1e-7)
    if not violating.size:
      chosen = tuple(
        max(
          (
            (float(choices[pair_index, representation, color].X),
             representation, color)
            for representation in range(len(domain))
            for color in range(state_count)
          ),
        )[1:]
        for pair_index, domain in enumerate(selected_row_domains)
      )
      chosen_representations = np.asarray(
        [item[0] for item in chosen], dtype=int
      )
      chosen_colors = np.asarray([item[1] for item in chosen], dtype=int)
      status = "floating_sat"
      break
    unseen = np.asarray(
      [int(row) for row in violating if int(row) not in active],
      dtype=np.int64,
    )
    if not unseen.size:
      break
    order = unseen[np.argsort(deficits[unseen])[-int(args.separation_batch):]]
    add_rows(order)

  exact = None
  color_witnesses = []
  quotient_witnesses = []
  if status == "floating_sat" and chosen_colors is not None:
    input_rows = tuple(itertools.product((0, 1), repeat=input_count))
    quotient_columns = [[] for _ in quotient_weights]
    color_columns = [[] for _ in range(state_bits)]
    color_by_pair = {
      pair: int(color) for pair, color in zip(valid_pairs, chosen_colors)
    }
    quotient_by_pair = {
      pair: words[int(representation)]
      for pair, words, representation in zip(
        valid_pairs, quotient_word_domains, chosen_representations
      )
    }
    predicate = []
    care = []
    for row in input_rows:
      left = sum(bit << bit_index for bit_index, bit in enumerate(row[:width]))
      right = sum(bit << bit_index for bit_index, bit in enumerate(row[width:]))
      cared = left < modulus and right < modulus
      expected = cared and left * right % modulus == target
      care.append(cared)
      predicate.append(expected)
      quotient = min(
        max(0, (left * right - target) // modulus), modulus - 2
      )
      fallback_quotient_bits = (
        _encodings(quotient + quotient_offset, quotient_weights)[0]
        if args.quotient_basis is not None
        else _encode(quotient, quotient_weights)
      )
      quotient_bits = quotient_by_pair.get((left, right), fallback_quotient_bits)
      for column, bit in zip(quotient_columns, quotient_bits):
        column.append(bit)
      color = color_by_pair.get((left, right), 0)
      for index, column in enumerate(color_columns):
        column.append((color >> (state_bits - 1 - index)) & 1)
      if expected:
        color_witnesses.append((left, right, color))
        quotient_witnesses.append({
          "x": left,
          "y": right,
          "quotient": quotient,
          "bits": quotient_bits,
          "state": color,
        })
    exact = synthesize_fixed_witness_qubo(
      predicate,
      input_count,
      tuple(quotient_columns + color_columns),
      care_mask=care,
      time_limit=float(args.recovery_time_limit),
      maximum_iterations=20000,
      cut_batch_size=65536,
      threads=int(args.threads),
    )
    status = exact.status

  payload = {
    "format": "cryptoqubo.modular-quotient-leaf.v1",
    "modulus": modulus,
    "target": target,
    "state_bits": state_bits,
    "residue_weights": tuple(1 << bit for bit in range(width)),
    "quotient_weights": quotient_weights,
    "quotient_offset": quotient_offset,
    "quotient_affine_offset": -quotient_offset,
    "exponent_weights": (),
    "exponent_positions": (),
    "exponent_linear_masks": None,
    "witness": (
      "four_color" if args.quotient_basis is None
      else "contextual_quotient_radix_state"
    ),
    "primitive_root": None,
    "exponent_code": None,
    "exponent_offset": 0,
    "scale": None,
    "color_witnesses": color_witnesses,
    "quotient_witnesses": quotient_witnesses,
    "correction_products": (),
    "canonical_binary": True,
    "out_of_range_is_dont_care": True,
    "canonical_quotient": False,
    "contextual_quotient": args.quotient_basis is not None,
    "input_variables": input_count,
    "auxiliary_variables": quotient_count + state_bits,
    "master_status": status if exact is None else "floating_sat",
    "master_iterations": iterations,
    "master_rows": len(active),
    "state_start_source": (
      None if args.state_start_source is None
      else args.state_start_source.as_posix()
    ),
    "result": None if exact is None else {
      key: value for key, value in asdict(exact).items()
      if key != "auxiliary_truth_columns"
    },
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(json.dumps({
    "modulus": modulus,
    "status": status,
    "master_iterations": iterations,
    "master_rows": len(active),
    "colors": None if chosen_colors is None else [
      int(np.count_nonzero(chosen_colors == color))
      for color in range(state_count)
    ],
  }), flush=True)


if __name__ == "__main__":
  main()

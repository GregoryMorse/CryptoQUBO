#!/usr/bin/env python3
"""Exact CP-SAT search for the optional, QUBO-stronger Sidon section."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import time


def nonlinear_state(exponent: int, mask: int) -> int:
  modulus = 1 << exponent
  singleton = tuple(
    (pow(1 + (1 << (index + 1)), -1, modulus) - 1) % modulus
    for index in range(exponent - 1)
  )
  inverse = pow(1 + 2 * mask, -1, modulus)
  affine = 1 + sum(
    singleton[index]
    for index in range(exponent - 1) if mask & (1 << index)
  )
  remainder = (inverse - affine) % modulus
  if remainder % 64:
    raise AssertionError("nonlinear inverse remainder lost its factor 64")
  return remainder // 64


def radix_candidates(basis: tuple[int, ...]) -> tuple[tuple[int, ...], ...]:
  result = []
  expected = 1 << (len(basis) - 5)
  for input_word in range(128):
    target = nonlinear_state(11, input_word) % 32
    candidates = tuple(
      output for output in range(1 << len(basis))
      if sum(
        ((output >> bit) & 1) * weight
        for bit, weight in enumerate(basis)
      ) % 32 == target
    )
    if len(candidates) != expected:
      raise AssertionError((basis, input_word, len(candidates)))
    result.append(candidates)
  return tuple(result)


def load_records(paths: list[Path]) -> list[dict]:
  records = []
  for path in paths:
    payload = json.loads(path.read_text(encoding="utf-8"))
    records.extend(
      record for record in payload.get("records", ())
      if record.get("selected_output_words")
    )
  return sorted(records, key=lambda record: (
    record["best_plane_collisions"],
    record.get("extra_weight_quadruple", ()),
  ))


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--ranking", type=Path, action="append", required=True)
  parser.add_argument("--record-rank", type=int, default=0)
  parser.add_argument("--timeout", type=float, default=1800.0)
  parser.add_argument("--workers", type=int, default=4)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  from ortools.sat.python import cp_model

  records = load_records(args.ranking)
  if not 0 <= args.record_rank < len(records):
    parser.error(
      f"record rank {args.record_rank} unavailable; have {len(records)}"
    )
  record = records[args.record_rank]
  basis = tuple(map(int, record["state_basis_mod_32"]))
  candidates = radix_candidates(basis)
  seed_outputs = tuple(map(int, record["selected_output_words"]))
  width = len(basis)
  model = cp_model.CpModel()
  choices = []
  output_bits = []
  for input_word in range(128):
    choice = model.new_int_var(
      0, len(candidates[input_word]) - 1, f"choice_{input_word}"
    )
    bits = [model.new_bool_var(f"out_{input_word}_{bit}")
            for bit in range(width)]
    table = []
    for index, output in enumerate(candidates[input_word]):
      table.append((index, *(
        (output >> bit) & 1 for bit in range(width)
      )))
    model.add_allowed_assignments([choice, *bits], table)
    choices.append(choice)
    output_bits.append(bits)
    seed_choice = candidates[input_word].index(seed_outputs[input_word])
    model.add_hint(choice, seed_choice)
    for bit in range(width):
      model.add_hint(bits[bit], (seed_outputs[input_word] >> bit) & 1)

  derivative_words = 0
  for difference in range(1, 128):
    derivatives = []
    for first in range(128):
      second = first ^ difference
      if first >= second:
        continue
      derivative = model.new_int_var(
        0, (1 << width) - 1, f"derword_{difference}_{first}"
      )
      bits = [model.new_bool_var(
        f"der_{difference}_{first}_{bit}"
      ) for bit in range(width)]
      for bit in range(width):
        model.add_bool_xor([
          output_bits[first][bit], output_bits[second][bit], bits[bit].Not()
        ])
      model.add(derivative == sum(
        (1 << bit) * bits[bit] for bit in range(width)
      ))
      derivatives.append(derivative)
      derivative_words += 1
    model.add_all_different(derivatives)

  solver = cp_model.CpSolver()
  solver.parameters.max_time_in_seconds = args.timeout
  solver.parameters.num_search_workers = args.workers
  solver.parameters.random_seed = args.seed
  solver.parameters.log_search_progress = True
  started = time.time()
  status_code = solver.solve(model)
  status = solver.status_name(status_code)
  selected = ()
  if status_code in (cp_model.FEASIBLE, cp_model.OPTIMAL):
    selected = tuple(
      sum(solver.value(output_bits[index][bit]) << bit
          for bit in range(width))
      for index in range(128)
    )
    for index, output in enumerate(selected):
      if output not in candidates[index]:
        raise AssertionError("CP-SAT selected a word outside its radix fiber")
    for difference in range(1, 128):
      derivative = {
        selected[first] ^ selected[first ^ difference]
        for first in range(128) if first < (first ^ difference)
      }
      if len(derivative) != 64:
        raise AssertionError("CP-SAT result is not plane-free")
  payload = {
    "format": "cryptoqubo.power-two-sidon-radix-cpsat.v1",
    "status": status,
    "record_rank": args.record_rank,
    "seed_plane_collisions": record["best_plane_collisions"],
    "extra_weight_quadruple": record["extra_weight_quadruple"],
    "state_basis_mod_32": list(basis),
    "input_words": 128,
    "output_bits": width,
    "representatives_per_input": len(candidates[0]),
    "derivative_words": derivative_words,
    "selected_output_words": list(selected),
    "conflicts": solver.num_conflicts,
    "branches": solver.num_branches,
    "wall_time_seconds": solver.wall_time,
    "runtime_seconds": time.time() - started,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({
    "status": status,
    "basis": list(basis),
    "runtime_seconds": payload["runtime_seconds"],
  }), flush=True)


if __name__ == "__main__":
  main()

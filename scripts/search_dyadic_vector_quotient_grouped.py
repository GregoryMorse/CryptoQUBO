#!/usr/bin/env python3
"""Exact integer grouped-QUBO tests for affine r=10 vector quotients."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import qubo_features  # noqa: E402
from scripts.search_dyadic_contribution_codebook import _target  # noqa: E402
from scripts.search_dyadic_contribution_stripped import _lift  # noqa: E402


def _solve(record: dict, bound: int, timeout: float, threads: int) -> dict:
  import gurobipy as gp
  from gurobipy import GRB

  _table, codes, _seeds, _offset, _inputs, _states = _target()
  targets = codes[:64]
  decoder = tuple(record["decoder_mod16"])
  columns = tuple(record["columns"])
  model = gp.Model("dyadic_vector_quotient_grouped")
  model.Params.OutputFlag = 0
  model.Params.Threads = threads
  model.Params.TimeLimit = timeout
  q = model.addVars(67, vtype=GRB.INTEGER, lb=-bound, ub=bound, name="q")
  valid_groups = [[] for _ in range(64)]
  for input_word in range(64):
    input_bits = tuple((input_word >> (5 - bit)) & 1 for bit in range(6))
    # Decoder input weights use x0..x5 order, while input_bits is x5..x0.
    decoder_input = tuple((input_word >> bit) & 1 for bit in range(6))
    for state_word in range(32):
      state_bits = tuple((state_word >> (4 - bit)) & 1 for bit in range(5))
      value = (
        decoder[0]
        + sum(weight * bit for weight, bit in zip(decoder[1:7], decoder_input))
        + sum(weight * bit for weight, bit in zip(decoder[7:], state_bits))
      ) % 16
      valid = value == targets[input_word]
      features = qubo_features((*input_bits, *state_bits))
      energy = gp.quicksum(feature * q[index]
                           for index, feature in enumerate(features) if feature)
      model.addConstr(energy >= (0 if valid else 1))
      if valid:
        valid_groups[input_word].append(energy)
  if any(not group for group in valid_groups):
    return {"status": "invalid_decoder", "verified": False}
  # Integer nonnegative energies: sum <= |F|-1 iff at least one is exactly zero.
  for group in valid_groups:
    model.addConstr(gp.quicksum(group) <= len(group) - 1)
  started = time.monotonic()
  model.optimize()
  status = "sat" if model.SolCount else (
    "unsat" if model.Status == GRB.INFEASIBLE else "unknown"
  )
  result = {
    "status": status,
    "verified": False,
    "seconds": time.monotonic() - started,
    "nodes": model.NodeCount,
    "valid_group_sizes": [len(group) for group in valid_groups],
  }
  if not model.SolCount:
    return result
  coefficients = tuple(int(round(q[index].X)) for index in range(67))
  for input_word in range(64):
    input_bits = tuple((input_word >> (5 - bit)) & 1 for bit in range(6))
    decoder_input = tuple((input_word >> bit) & 1 for bit in range(6))
    valid_zero = False
    for state_word in range(32):
      state_bits = tuple((state_word >> (4 - bit)) & 1 for bit in range(5))
      decoded = (
        decoder[0]
        + sum(weight * bit for weight, bit in zip(decoder[1:7], decoder_input))
        + sum(weight * bit for weight, bit in zip(decoder[7:], state_bits))
      ) % 16 == targets[input_word]
      energy = sum(value * feature for value, feature in zip(
        coefficients, qubo_features((*input_bits, *state_bits)),
      ))
      if energy < 0 or (energy == 0 and not decoded):
        raise AssertionError("grouped QUBO failed exhaustive relation audit")
      valid_zero |= decoded and energy == 0
    if not valid_zero:
      raise AssertionError("grouped QUBO misses a semantic witness")
  result.update({
    "verified": True,
    "coefficients_reduced": list(coefficients),
    "coefficients_full": list(_lift(coefficients)),
    "maximum_absolute_coefficient": max(map(abs, coefficients)),
    "nnz": sum(value != 0 for value in coefficients),
    "total_radix_variables": 23,
  })
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--input", type=Path, required=True)
  parser.add_argument("--output", type=Path, required=True)
  parser.add_argument("--bound", type=int, default=4096)
  parser.add_argument("--timeout", type=float, default=30.0)
  parser.add_argument("--threads", type=int, default=1)
  args = parser.parse_args()
  source = json.loads(args.input.read_text(encoding="utf-8"))
  results = []
  for record in source.get("affine_survivor_records", []):
    solved = _solve(record, args.bound, args.timeout, args.threads)
    results.append({**record, **solved})
    if solved["verified"]:
      break
  payload = {
    "format": "cryptoqubo.dyadic-vector-quotient-grouped.v1",
    "source": str(args.input),
    "coefficient_bound": args.bound,
    "tested": len(results),
    "sat": sum(result["verified"] for result in results),
    "unsat": sum(result["status"] == "unsat" for result in results),
    "unknown": sum(result["status"] == "unknown" for result in results),
    "results": results,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in
                    ("tested", "sat", "unsat", "unknown")}))


if __name__ == "__main__":
  main()

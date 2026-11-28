#!/usr/bin/env python3
"""Resumable SAT/Farkas search for a shared multiplication carry tile."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import tempfile

from sat_qubo.bool_qubo import (
  MultiplicationStateCodeConflict,
  MultiplicationTileSynthesisResult,
  synthesize_multiplication_carry_tile,
)


def _load_checkpoint(
    path: Path, factor_bits: int, block_bits: int, state_bits: int
) -> tuple[MultiplicationStateCodeConflict, ...]:
  if not path.exists():
    return ()
  payload = json.loads(path.read_text())
  expected = (factor_bits, block_bits, state_bits)
  observed = (
    payload["factor_bits"],
    payload["block_bits"],
    payload["state_bits"],
  )
  if observed != expected:
    raise ValueError(
      f"checkpoint dimensions {observed} do not match requested {expected}"
    )
  conflicts = []
  for saved in payload.get("conflicts", ()):
    if isinstance(saved, list):
      # Version-one checkpoints stored only partial code nogoods.
      conflicts.append(MultiplicationStateCodeConflict(
        choices=tuple(
          tuple(int(value) for value in choice) for choice in saved
        )
      ))
    else:
      conflicts.append(MultiplicationStateCodeConflict(
        choices=tuple(
          tuple(int(value) for value in choice)
          for choice in saved.get("choices", ())
        ),
        legal_rows=tuple(int(row) for row in saved.get("legal_rows", ())),
        false_rows=tuple(int(row) for row in saved.get("false_rows", ())),
      ))
  return tuple(conflicts)


def _save_checkpoint(
    path: Path, result: MultiplicationTileSynthesisResult
) -> None:
  payload = {
    "status": result.status,
    "factor_bits": result.factor_bits,
    "block_bits": result.block_bits,
    "state_bits": result.state_bits,
    "state_encoding": result.state_encoding,
    "coefficients": result.coefficients,
    "conflicts": [
      {
        "choices": conflict.choices,
        "legal_rows": conflict.legal_rows,
        "false_rows": conflict.false_rows,
      }
      for conflict in result.conflicts
    ],
    "sat_iterations": result.sat_iterations,
    "lp_checks": result.lp_checks,
    "elapsed_seconds": result.elapsed_seconds,
    "minimum_false_energy": result.minimum_false_energy,
    "maximum_zero_error": result.maximum_zero_error,
    "message": result.message,
  }
  path.parent.mkdir(parents=True, exist_ok=True)
  with tempfile.NamedTemporaryFile(
      "w", dir=path.parent, prefix=path.name + ".", delete=False
  ) as temporary:
    json.dump(payload, temporary, indent=2, sort_keys=True)
    temporary.write("\n")
    temporary_path = Path(temporary.name)
  os.replace(temporary_path, path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("factor_bits", type=int)
  parser.add_argument("--block-bits", type=int, default=1)
  parser.add_argument("--state-bits", type=int)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--max-iterations", type=int)
  parser.add_argument("--sat-solver", default="cadical195")
  parser.add_argument("--checkpoint", type=Path)
  parser.add_argument(
    "--gurobi-license",
    type=Path,
    help="set GRB_LICENSE_FILE without inspecting the licence file",
  )
  arguments = parser.parse_args()
  if arguments.gurobi_license is not None:
    os.environ["GRB_LICENSE_FILE"] = str(arguments.gurobi_license.resolve())
  state_bits = arguments.state_bits
  if state_bits is None:
    maximum_states = (1 << arguments.factor_bits) - 1
    state_bits = (maximum_states - 1).bit_length()
  initial_conflicts = ()
  if arguments.checkpoint is not None:
    initial_conflicts = _load_checkpoint(
      arguments.checkpoint,
      arguments.factor_bits,
      arguments.block_bits,
      state_bits,
    )
  result = synthesize_multiplication_carry_tile(
    arguments.factor_bits,
    arguments.block_bits,
    state_bits=state_bits,
    timeout=arguments.timeout,
    max_iterations=arguments.max_iterations,
    initial_conflicts=initial_conflicts,
    sat_solver=arguments.sat_solver,
  )
  if arguments.checkpoint is not None:
    _save_checkpoint(arguments.checkpoint, result)
  print(json.dumps({
    "status": result.status,
    "factor_bits": result.factor_bits,
    "block_bits": result.block_bits,
    "state_bits": result.state_bits,
    "conflicts": len(result.conflicts),
    "sat_iterations": result.sat_iterations,
    "lp_checks": result.lp_checks,
    "elapsed_seconds": result.elapsed_seconds,
    "minimum_false_energy": result.minimum_false_energy,
    "maximum_zero_error": result.maximum_zero_error,
    "message": result.message,
  }, indent=2, sort_keys=True))


if __name__ == "__main__":
  main()

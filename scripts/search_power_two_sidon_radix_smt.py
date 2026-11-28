#!/usr/bin/env python3
"""Solve the optional, QUBO-stronger dyadic Sidon-section problem as SMT.

For every nonzero input difference ``a``, the 64 unordered input pairs
``{x, x xor a}`` must receive 64 distinct output differences.  This is
equivalent to excluding every selected affine two-plane, but represents the
condition with 128 eight-bit output words and 127 ``Distinct`` constraints
instead of millions of one-hot clauses.

SAT is only the graph-feasibility layer.  A returned section is immediately
checked by the full continuous ideal-QUBO LP before it is called a QUBO.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = Path(__file__).resolve().parent
for directory in (ROOT, SCRIPTS):
  if str(directory) not in sys.path:
    sys.path.insert(0, str(directory))

from search_power_two_ambiguous_state_cegar import (
  AmbiguousStateCodebook,
  parse_basis,
)
from search_power_two_plane_free_radix import candidate_outputs


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("exponent", type=int, nargs="?", default=11)
  parser.add_argument(
    "--state-basis", type=parse_basis,
    default=parse_basis("1,2,4,8,16,1,2,4"),
  )
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--timeout", type=float, default=0.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  try:
    import z3
  except ImportError as error:
    parser.error(f"z3-solver is required: {error}")

  started = time.time()
  codebook = AmbiguousStateCodebook(args.exponent, args.state_basis, args.seed)
  candidates = candidate_outputs(codebook)
  input_count, candidates_per_input = candidates.shape
  output_bits = codebook.output_width
  words = [z3.BitVec(f"state_{index}", output_bits)
           for index in range(input_count)]
  solver = z3.Solver()
  solver.set(random_seed=args.seed)
  if args.timeout:
    solver.set(timeout=max(1, int(args.timeout * 1000)))
  if args.threads > 1:
    solver.set(threads=args.threads)

  for input_word, values in enumerate(candidates):
    solver.add(z3.Or(*[
      words[input_word] == int(value) for value in values
    ]))
  difference_constraints = 0
  for difference in range(1, input_count):
    differences = [
      words[first] ^ words[first ^ difference]
      for first in range(input_count)
      if first < (first ^ difference)
    ]
    if len(differences) != input_count // 2:
      raise AssertionError("input difference did not form a perfect matching")
    solver.add(z3.Distinct(*differences))
    difference_constraints += 1

  result = solver.check()
  if result == z3.sat:
    status = "sidon-section-sat"
  elif result == z3.unsat:
    status = "sidon-section-unsat"
  else:
    status = "sidon-section-unknown"
  selected_outputs: tuple[int, ...] = ()
  selected_rows: tuple[int, ...] = ()
  coefficients: tuple[float, ...] = ()
  lp_status = None
  lp_message = None
  if result == z3.sat:
    model = solver.model()
    selected_outputs = tuple(
      model.evaluate(word, model_completion=True).as_long() for word in words
    )
    for input_word, output in enumerate(selected_outputs):
      if output not in set(map(int, candidates[input_word])):
        raise AssertionError("SMT model chose a word outside its radix fiber")
    for difference in range(1, input_count):
      seen = {
        selected_outputs[first] ^ selected_outputs[first ^ difference]
        for first in range(input_count)
        if first < (first ^ difference)
      }
      if len(seen) != input_count // 2:
        raise AssertionError("SMT model is not a Sidon section")
    selected_rows = tuple(
      input_word | (output << codebook.input_width)
      for input_word, output in enumerate(selected_outputs)
    )
    primal = codebook.primal(selected_rows)
    lp_status = int(primal.status)
    lp_message = primal.message
    if primal.status == 0:
      candidate = tuple(float(value) for value in primal.x)
      verified, message = codebook.verify(candidate)
      if not verified:
        raise RuntimeError(message)
      coefficients = candidate
      status = "positive-full-cube-margin"
    else:
      status = "sidon-section-sat-lp-infeasible"

  statistics = {str(key): solver.statistics().get_key_value(key)
                for key in solver.statistics().keys()}
  payload = {
    "format": "cryptoqubo.power-two-sidon-radix-smt.v1",
    "status": status,
    "exponent": args.exponent,
    "state_basis": list(args.state_basis),
    "seed": args.seed,
    "input_words": input_count,
    "output_bits": output_bits,
    "representatives_per_input": candidates_per_input,
    "difference_all_different_constraints": difference_constraints,
    "selected_output_words": list(selected_outputs),
    "selected_rows": list(selected_rows),
    "lp_status": lp_status,
    "lp_message": lp_message,
    "coefficients": list(coefficients),
    "solver_reason_unknown": solver.reason_unknown()
      if result == z3.unknown else None,
    "solver_statistics": statistics,
    "runtime_seconds": time.time() - started,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({
    "status": status,
    "runtime_seconds": payload["runtime_seconds"],
    "reason_unknown": payload["solver_reason_unknown"],
  }), flush=True)


if __name__ == "__main__":
  main()

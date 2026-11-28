#!/usr/bin/env python3
"""Search compact max-Q=2 joint tiles for the modulus-512 inverse leaf.

The existing 22-variable max-Q=3 compiler consists of two fixed-one bits,
eight copy wires, and four overlapping majority corrections.  This script
replaces the five active copy wires and all four majority penalties by one
exact Boolean graph separator.  Optional clones test whether one or two
radix-absorbed state coordinates suffice to reduce the joint tile to the
coefficient alphabet {-2,-1,0,1,2}.
"""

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

from sat_qubo.factoring_qubo import get_qubo_unenc_solve, shuffle_coeffs
from sat_qubo.modular_qubo import qubo_energy


TRIPLES = ((0, 1, 4), (0, 1, 3), (0, 1, 2), (0, 2, 3))
BASE_VARIABLES = 14


def graph_relation(values, clones: tuple[int, ...]) -> bool:
  left = values[:5]
  right = values[5:10]
  outputs = values[10:14]
  if left != right:
    return False
  if any(
      outputs[number]
      != int(sum(right[index] for index in triple) >= 2)
      for number, triple in enumerate(TRIPLES)
  ):
    return False
  return all(
    values[BASE_VARIABLES + number] == values[source]
    for number, source in enumerate(clones)
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
    "--clones", default="",
    help="comma-separated base-variable indices to clone (0..13)",
  )
  parser.add_argument("--timeout", type=float, default=120.0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument(
    "--continuous", action="store_true",
    help="solve the coefficient relaxation as a necessary feasibility test",
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  clones = tuple(
    int(value) for value in args.clones.split(",") if value.strip()
  )
  if any(source < 0 or source >= BASE_VARIABLES for source in clones):
    parser.error("clone indices must lie in 0..13")
  variables = BASE_VARIABLES + len(clones)

  started = time.monotonic()
  solver_arguments = dict(
    nomin=True, coefficient_bound=2, timeout=args.timeout,
    threads=args.threads, relax_integrality=args.continuous, msg=False,
  )
  if args.continuous:
    result = None
    status = get_qubo_unenc_solve(
      lambda *values: graph_relation(values, clones),
      variables, 0, status_only=True, **solver_arguments,
    )
    status = f"relaxation_{status}"
  else:
    result, status = get_qubo_unenc_solve(
      lambda *values: graph_relation(values, clones),
      variables, 0, return_status=True, **solver_arguments,
    )
  coefficients = ()
  verified = False
  if result is not None:
    coefficients = tuple(shuffle_coeffs(result[0], variables, 0))
    verified = True
    for values in itertools.product((0, 1), repeat=variables):
      energy = qubo_energy(coefficients, values)
      valid = graph_relation(values, clones)
      if energy < 0 or (energy == 0) != valid:
        verified = False
        raise AssertionError(
          f"joint-tile verification failed at {values}: {energy}, {valid}"
        )

  payload = {
    "format": "cryptoqubo.dyadic512-joint-majority-tile.v1",
    "status": "sat" if coefficients and verified else status,
    "clones": list(clones),
    "variables": variables,
    "coefficient_bound": 2,
    "continuous_coefficients": args.continuous,
    "elapsed_seconds": time.monotonic() - started,
    "verified": verified,
    "coefficients": list(coefficients),
    "max_abs_coefficient": (
      max(map(abs, coefficients), default=0) if coefficients else None
    ),
    "nonzero_coefficients": sum(value != 0 for value in coefficients),
    "coefficient_l1": sum(map(abs, coefficients)),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "clones", "variables", "elapsed_seconds", "verified",
    "max_abs_coefficient", "nonzero_coefficients",
  )}))


if __name__ == "__main__":
  main()

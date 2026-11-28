#!/usr/bin/env python3
"""Search arithmetic-relation circuits without solving QUBO coefficients."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.arithmetic_circuit_synthesis import (
  synthesize_windowed_multiplication_circuit,
  synthesize_windowed_square_circuit,
)


def _candidate(candidate):
  tile = candidate.tile
  return {
    "boundaries": candidate.boundaries,
    "auxiliary_variables": tile.local_auxiliaries,
    "maximum_absolute_coefficient": tile.maximum_absolute_coefficient,
    "quadratic_terms": tile.quadratic_terms,
    "message": tile.message,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
    "--output",
    type=Path,
    default=Path(
      "research_results/arithmetic_relation_circuits/window_search.json"
    ),
  )
  args = parser.parse_args()
  searches = (
    synthesize_windowed_multiplication_circuit(3, 3),
    synthesize_windowed_multiplication_circuit(4, 4),
    synthesize_windowed_square_circuit(6),
  )
  payload = {
    "format": "cryptoqubo.arithmetic-relation-circuit-search",
    "objective": [
      "auxiliary_variables",
      "maximum_absolute_coefficient",
      "quadratic_terms",
    ],
    "coefficient_solver_used": False,
    "results": [
      {
        "relation": result.relation,
        "widths": result.widths,
        "explored_circuits": result.explored_circuits,
        "best": _candidate(result.best),
        "pareto_frontier": [
          _candidate(candidate) for candidate in result.pareto_frontier
        ],
      }
      for result in searches
    ],
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(
    json.dumps(payload, indent=2) + "\n", encoding="utf-8"
  )
  print(json.dumps(payload, indent=2))
  print(args.output)


if __name__ == "__main__":
  main()

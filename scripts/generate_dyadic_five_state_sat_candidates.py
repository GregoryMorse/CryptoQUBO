#!/usr/bin/env python3
"""Generate diverse transversals satisfying compact relation-group clauses."""

from __future__ import annotations

import argparse
from itertools import combinations
import json
from pathlib import Path
import random
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.analyze_dyadic_five_state_relation_group import _load_cuts  # noqa: E402
from scripts.search_dyadic_five_state_transversal_benders import (  # noqa: E402
  _expand_full_relation_affine_orbit,
  _setup,
)


def _anf_masks(input_count=9, maximum_degree=3):
  masks = [0]
  for degree in range(1, maximum_degree + 1):
    masks.extend(sum(1 << index for index in term)
                 for term in combinations(range(input_count), degree))
  return tuple(masks)


def _anf_truth(terms):
  return tuple(
    sum(mask == 0 or (row & mask) == mask for mask in terms) & 1
    for row in range(512)
  )


def _maxsat_projected_candidates(
    clauses, count, seed, inherited, reference_mode="anf3",
):
  from pysat.examples.rc2 import RC2
  from pysat.formula import WCNF
  generator = random.Random(seed)
  masks = _anf_masks()
  references = [tuple(inherited), tuple(1 - value for value in inherited)]
  while len(references) < count * 3:
    if reference_mode == "inherited-neighborhood":
      reference = list(inherited)
      for row in generator.sample(range(512), generator.randint(1, 64)):
        reference[row] ^= 1
      references.append(tuple(reference))
    else:
      term_count = generator.randint(1, 12)
      references.append(_anf_truth(generator.sample(masks, term_count)))
  candidates = []
  seen = set()
  distances = []
  for reference in references:
    formula = WCNF()
    for clause in clauses:
      formula.append(clause)
    for row, selected in enumerate(reference):
      formula.append([row + 1 if selected else -(row + 1)], weight=1)
    with RC2(formula, solver="cadical195") as solver:
      model = solver.compute()
      if model is None:
        break
      choices = tuple(int(model[row] > 0) for row in range(512))
      distance = int(solver.cost)
    if choices in seen:
      continue
    seen.add(choices)
    candidates.append(choices)
    distances.append(distance)
    if len(candidates) >= count:
      break
  return candidates, distances


def generate(paths, count, seed, mode="random-sat"):
  from pysat.solvers import Solver
  records, files = _load_cuts(paths)
  orbit, automorphisms = _expand_full_relation_affine_orbit(
    records, _setup()[6],
  )
  clauses = [
    [-(row + 1) if selected else row + 1 for row, selected in record]
    for record in orbit
  ]
  generator = random.Random(seed)
  distances = []
  if mode in ("maxsat-projected-anf3", "maxsat-inherited-neighborhood"):
    candidates, distances = _maxsat_projected_candidates(
      clauses, count, seed, _setup()[7],
      "inherited-neighborhood" if mode == "maxsat-inherited-neighborhood"
      else "anf3",
    )
  else:
    candidates = []
    with Solver(name="cadical195", bootstrap_with=clauses) as solver:
      while len(candidates) < count:
        phases = [row + 1 if generator.getrandbits(1) else -(row + 1)
                  for row in range(512)]
        solver.set_phases(phases)
        if not solver.solve():
          break
        model = solver.get_model()
        choices = tuple(int(model[row] > 0) for row in range(512))
        candidates.append(choices)
        solver.add_clause([
          -(row + 1) if selected else row + 1
          for row, selected in enumerate(choices)
        ])
  return {
    "format": "cryptoqubo.dyadic-five-state-sat-candidates.v1",
    "verified": True, "source_files": list(files),
    "base_cuts": len(records), "orbit_cuts": len(orbit),
    "relation_affine_automorphisms": automorphisms,
    "seed": seed, "mode": mode, "requested": count,
    "generated": len(candidates),
    "projection_distance_min": min(distances) if distances else None,
    "projection_distance_max": max(distances) if distances else None,
    "projection_distance_mean": (
      sum(distances) / len(distances) if distances else None
    ),
    "candidates": [list(candidate) for candidate in candidates],
  }


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--cuts", type=Path, action="append", required=True)
  parser.add_argument("--count", type=int, default=512)
  parser.add_argument("--seed", type=int, default=20260818)
  parser.add_argument("--mode", choices=(
    "random-sat", "maxsat-projected-anf3",
    "maxsat-inherited-neighborhood",
  ), default="random-sat")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = generate(args.cuts, args.count, args.seed, args.mode)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "verified", "base_cuts", "orbit_cuts", "generated",
  )}))


if __name__ == "__main__":
  main()

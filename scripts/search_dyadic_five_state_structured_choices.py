#!/usr/bin/env python3
"""Search low-complexity ANF rules for the r=10 five-state transversal."""

from __future__ import annotations

import argparse
from itertools import combinations
import json
from pathlib import Path
import sys
import time

import numpy as np
from scipy import sparse


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import qubo_features  # noqa: E402
from scripts.search_dyadic_five_state_transversal_benders import (  # noqa: E402
  _integerize,
  _setup,
)


def _monomials(input_count=9):
  """Return constant, linear, then quadratic ANF masks."""
  return (0, *[1 << index for index in range(input_count)], *[
    (1 << first) | (1 << second)
    for first in range(input_count)
    for second in range(first + 1, input_count)
  ])


def _choices_for_terms(terms, rows=512):
  values = []
  for row in range(rows):
    value = 0
    for mask in terms:
      value ^= int(mask == 0 or (row & mask) == mask)
    values.append(value)
  return tuple(values)


def _candidate_terms(family, maximum_terms):
  monomials = _monomials()
  if family == "affine":
    monomials = monomials[:10]
    for bitset in range(1 << len(monomials)):
      yield tuple(monomials[index] for index in range(len(monomials))
                  if bitset & (1 << index))
    return
  for count in range(maximum_terms + 1):
    yield from combinations(monomials, count)


def _verify(coefficients, bits, margins, labels, packed, choices):
  for index, row_bits in enumerate(bits):
    energy = sum(c * f for c, f in zip(
      coefficients, qubo_features(tuple(map(int, row_bits))),
    ))
    if energy < int(margins[index]):
      return False
  for row, selected in enumerate(choices):
    index = (packed[row] << 5) | labels[row][selected]
    energy = sum(c * f for c, f in zip(
      coefficients, qubo_features(tuple(map(int, bits[index]))),
    ))
    if energy != 0:
      return False
  return True


def search(args):
  import gurobipy as gp
  from gurobipy import GRB
  started = time.monotonic()
  (_source, offset, weights, bits, features, margins,
   labels, _inherited, packed) = _setup()
  model = gp.Model("five-state-structured-choice")
  model.Params.OutputFlag = int(args.verbose)
  model.Params.Threads = args.threads
  model.Params.Method = 1  # Dual simplex benefits from repeated related LPs.
  model.Params.Seed = args.seed
  q = model.addMVar(features.shape[1], lb=-GRB.INFINITY, name="q")
  model.addMConstr(features, q, GRB.GREATER_EQUAL, margins)
  model.setObjective(0.0)
  tested = infeasible = unknown = 0
  hit = None
  termination = "candidate/time bound"
  exhausted = True
  for ordinal, terms in enumerate(_candidate_terms(
    args.family, args.maximum_terms,
  )):
    if ordinal % args.shard_count != args.shard_index:
      continue
    remaining = args.timeout - (time.monotonic() - started)
    if remaining <= 0:
      exhausted = False
      break
    choices = _choices_for_terms(terms)
    indices = [(packed[row] << 5) | labels[row][choices[row]]
               for row in range(512)]
    equality = features[indices]
    selected = model.addMConstr(
      equality, q, GRB.EQUAL, np.zeros(512), name=f"selected_{ordinal}",
    )
    model.Params.TimeLimit = max(0.01, min(args.per_candidate_timeout, remaining))
    model.optimize()
    tested += 1
    if model.SolCount:
      coefficients = _integerize(q.X)
      if _verify(coefficients, bits, margins, labels, packed, choices):
        hit = {
          "ordinal": ordinal, "anf_masks": list(terms),
          "selected_labels": [labels[row][choices[row]] for row in range(512)],
          "coefficients": list(coefficients),
          "maximum_absolute_coefficient": max(map(abs, coefficients)),
          "nnz": sum(value != 0 for value in coefficients),
        }
        termination = "verified structured transversal found"
        model.remove(selected)
        break
      unknown += 1
    elif model.Status == GRB.INFEASIBLE:
      infeasible += 1
    else:
      unknown += 1
    model.remove(selected)
    model.update()
  model.dispose()
  if hit is None and exhausted:
    termination = "structured family exhausted"
  return {
    "format": "cryptoqubo.dyadic-five-state-structured-choices.v1",
    "status": "sat" if hit else (
      "unsat" if exhausted and unknown == 0 else "unknown"
    ),
    "verified": hit is not None, "variables": 23,
    "decoder_offset": offset, "decoder_weights": list(weights),
    "family": args.family, "maximum_terms": args.maximum_terms,
    "shard_index": args.shard_index, "shard_count": args.shard_count,
    "tested": tested, "infeasible": infeasible, "unknown": unknown,
    "elapsed_seconds": time.monotonic() - started,
    "termination": termination, "result": hit,
  }


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--family", choices=("affine", "sparse-quadratic"),
                      default="affine")
  parser.add_argument("--maximum-terms", type=int, default=3)
  parser.add_argument("--timeout", type=float, default=300)
  parser.add_argument("--per-candidate-timeout", type=float, default=10)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--seed", type=int, default=20260818)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--verbose", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not 0 <= args.shard_index < args.shard_count:
    parser.error("shard index must be in [0, shard count)")
  payload = search(args)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "verified", "family", "shard_index", "tested",
    "infeasible", "unknown", "elapsed_seconds", "termination",
  )}))


if __name__ == "__main__":
  main()

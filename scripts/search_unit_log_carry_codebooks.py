#!/usr/bin/env python3
"""Search semantic carry-product codebooks for compact unit-log QUBOs.

For the triangular map ``e = log_5(1 + 4*z)``, the new exponent bit obeys

  e_j = z_j XOR c_j.

Natural auxiliaries include the carry itself and a product of literals of
``z_j`` and the carry ``c_j``.  This script enumerates those choices
independently at every level, then checks the resulting fixed codebook with
a continuous LP.  The LP has no combinatorial auxiliary-label decisions.
"""

from __future__ import annotations

import argparse
import itertools
import json
import multiprocessing
from pathlib import Path
import sys
import time

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_array

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_power_two_unit_log_qubo import _features, _graph


_FORM_NAMES = ("c", "zc", "zN", "Nc", "NN")
_CONTEXT: dict[str, object] = {}


def _literal_product(name: str, z: int, carry: int) -> int:
  if name == "c":
    return carry
  if name == "zc":
    return z & carry
  if name == "zN":
    return z & (carry ^ 1)
  if name == "Nc":
    return (z ^ 1) & carry
  if name == "NN":
    return (z ^ 1) & (carry ^ 1)
  raise ValueError(f"unknown carry product {name!r}")


def _check(choices: tuple[str, ...]) -> dict[str, object]:
  graph = _CONTEXT["graph"]
  matrix = _CONTEXT["matrix"]
  valid = _CONTEXT["valid"]
  row_index = _CONTEXT["row_index"]
  width = _CONTEXT["width"]
  coefficient_bound = _CONTEXT["coefficient_bound"]
  timeout = _CONTEXT["timeout"]
  zero_rows = []
  for original in graph:
    labels = tuple(
      _literal_product(
        choice,
        original[bit],
        original[bit] ^ original[width + bit],
      )
      for bit, choice in enumerate(choices, start=2)
    )
    zero_rows.append(row_index[(original, labels)])
  started = time.perf_counter()
  result = linprog(
    np.zeros(matrix.shape[1]),
    A_ub=-matrix,
    b_ub=-np.where(valid, 0, 1),
    A_eq=matrix[zero_rows],
    b_eq=np.zeros(len(zero_rows)),
    bounds=(-coefficient_bound, coefficient_bound),
    method="highs",
    options={"time_limit": timeout},
  )
  return {
    "choices": list(choices),
    "status": "sat" if result.success else "unsat_or_timeout",
    "solver_status": int(result.status),
    "seconds": time.perf_counter() - started,
    "coefficients": (
      [float(value) for value in result.x] if result.success else None
    ),
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("exponent", type=int)
  parser.add_argument("--prefix", choices=_FORM_NAMES, nargs="*", default=())
  parser.add_argument("--workers", type=int, default=1)
  parser.add_argument("--coefficient-bound", type=float, default=1024)
  parser.add_argument("--timeout", type=float, default=120)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  width = args.exponent - 2
  auxiliary_bits = args.exponent - 4
  prefix = tuple(args.prefix)
  if not 5 <= args.exponent <= 10:
    parser.error("require 5 <= exponent <= 10")
  if len(prefix) > auxiliary_bits:
    parser.error("prefix is longer than the auxiliary codebook")
  graph = _graph(args.exponent)
  graph_set = set(graph)
  originals = tuple(itertools.product((0, 1), repeat=2 * width))
  auxiliaries = tuple(itertools.product((0, 1), repeat=auxiliary_bits))
  lifted = tuple(
    (original, auxiliary)
    for original in originals
    for auxiliary in auxiliaries
  )
  matrix = csr_array(np.asarray(
    [_features(original + auxiliary) for original, auxiliary in lifted],
    dtype=np.int8,
  ))
  _CONTEXT.update({
    "graph": graph,
    "matrix": matrix,
    "valid": np.asarray(
      [original in graph_set for original, _ in lifted],
      dtype=bool,
    ),
    "row_index": {row: index for index, row in enumerate(lifted)},
    "width": width,
    "coefficient_bound": args.coefficient_bound,
    "timeout": args.timeout,
  })
  suffixes = itertools.product(
    _FORM_NAMES, repeat=auxiliary_bits - len(prefix)
  )
  candidates = (prefix + suffix for suffix in suffixes)
  results = []
  if args.workers == 1:
    iterator = map(_check, candidates)
    pool = None
  else:
    pool = multiprocessing.get_context("fork").Pool(args.workers)
    iterator = pool.imap_unordered(_check, candidates, chunksize=1)
  try:
    for result in iterator:
      results.append(result)
      print(json.dumps({
        key: value for key, value in result.items()
        if key != "coefficients"
      }), flush=True)
  finally:
    if pool is not None:
      pool.close()
      pool.join()
  payload = {
    "exponent": args.exponent,
    "auxiliary_variables": auxiliary_bits,
    "semantic_family": "per-level literal product of z_j and carry c_j",
    "results": results,
  }
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
      json.dumps(payload, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
  main()

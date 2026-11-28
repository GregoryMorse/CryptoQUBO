#!/usr/bin/env python3
"""Search invertible carry-controlled shears of a unit-log codebook.

Given an exact exponent-r codebook, compute the next triangular carry ``c``
and a semantic product bit ``t``.  Candidate exponent-(r+1) state labels are

  a_i' = a_i XOR control  for indices selected by a nonzero mask,
  a_new = t.

Here ``control`` may be either ``t`` or ``c``.  Both are invertible
conditional relabellings of the previous auxiliary state.  Carry-controlled
shears are important because they put the next transition bit into the
coordinate system before appending the product needed by the new XOR.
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


_FORMS = ("zc", "zN", "Nc", "NN")
_CONTEXT: dict[str, object] = {}


def _product(name: str, z: int, carry: int) -> int:
  z_literal = z ^ int(name[0] == "N")
  carry_literal = carry ^ int(name[1] == "N")
  return z_literal & carry_literal


def _check(candidate: tuple[str, str, int]) -> dict[str, object]:
  control_name, form, mask = candidate
  graph = _CONTEXT["graph"]
  matrix = _CONTEXT["matrix"]
  valid = _CONTEXT["valid"]
  row_index = _CONTEXT["row_index"]
  old_labels = _CONTEXT["old_labels"]
  old_width = _CONTEXT["old_width"]
  carries = _CONTEXT["carries"]
  bound = _CONTEXT["bound"]
  timeout = _CONTEXT["timeout"]
  zero_rows = []
  for original in graph:
    low = sum(
      original[bit] << bit for bit in range(old_width)
    )
    carry = carries[low]
    new_bit = _product(form, original[old_width], carry)
    control = carry if control_name == "carry" else new_bit
    labels = tuple(
      bit ^ (control if (mask >> index) & 1 else 0)
      for index, bit in enumerate(old_labels[low])
    ) + (new_bit,)
    zero_rows.append(row_index[(original, labels)])
  started = time.perf_counter()
  result = linprog(
    np.zeros(matrix.shape[1]),
    A_ub=-matrix,
    b_ub=-np.where(valid, 0, 1),
    A_eq=matrix[zero_rows],
    b_eq=np.zeros(len(zero_rows)),
    bounds=(-bound, bound),
    method="highs",
    options={"time_limit": timeout},
  )
  return {
    "control": control_name,
    "form": form,
    "shear_mask": mask,
    "status": "sat" if result.success else "unsat_or_timeout",
    "solver_status": int(result.status),
    "seconds": time.perf_counter() - started,
    "coefficients": (
      [float(value) for value in result.x] if result.success else None
    ),
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("certificate", type=Path)
  parser.add_argument("--workers", type=int, default=1)
  parser.add_argument(
    "--control", choices=("product", "carry"), default="product"
  )
  parser.add_argument("--coefficient-bound", type=float, default=1024)
  parser.add_argument("--timeout", type=float, default=300)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  payload = json.loads(args.certificate.read_text(encoding="utf-8"))
  base = next(
    attempt for attempt in payload["attempts"]
    if attempt.get("status") == "sat"
  )
  old_exponent = int(base["exponent"])
  exponent = old_exponent + 1
  old_width = old_exponent - 2
  width = exponent - 2
  old_auxiliaries = int(base["auxiliary_variables"])
  graph = _graph(exponent)
  graph_set = set(graph)
  old_graph = _graph(old_exponent)
  old_labels = {
    sum(row[bit] << bit for bit in range(old_width)):
    tuple(int(value) for value in row[-old_auxiliaries:])
    for row in base["selected_auxiliary_codebook"]
  }
  carries = {
    low: (
      graph[low][old_width] ^ graph[low][width + old_width]
    )
    for low in range(1 << old_width)
  }
  auxiliaries = old_auxiliaries + 1
  originals = tuple(itertools.product((0, 1), repeat=2 * width))
  auxiliary_words = tuple(
    itertools.product((0, 1), repeat=auxiliaries)
  )
  lifted = tuple(
    (original, auxiliary)
    for original in originals
    for auxiliary in auxiliary_words
  )
  matrix = csr_array(np.asarray(
    [_features(original + auxiliary) for original, auxiliary in lifted],
    dtype=np.int8,
  ))
  _CONTEXT.update({
    "graph": graph,
    "matrix": matrix,
    "valid": np.asarray(
      [original in graph_set for original, _ in lifted], dtype=bool
    ),
    "row_index": {row: index for index, row in enumerate(lifted)},
    "old_labels": old_labels,
    "old_width": old_width,
    "carries": carries,
    "bound": args.coefficient_bound,
    "timeout": args.timeout,
  })
  candidates = tuple(
    (args.control, form, mask)
    for form in _FORMS
    for mask in range(1, 1 << old_auxiliaries)
  )
  if args.workers == 1:
    iterator = map(_check, candidates)
    pool = None
  else:
    pool = multiprocessing.get_context("fork").Pool(args.workers)
    iterator = pool.imap_unordered(_check, candidates, chunksize=1)
  results = []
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
  output = {
    "base_exponent": old_exponent,
    "target_exponent": exponent,
    "semantic_family": (
      f"{args.control}-controlled invertible state shear with carry product"
    ),
    "results": results,
  }
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
      json.dumps(output, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
  main()

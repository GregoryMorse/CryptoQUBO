#!/usr/bin/env python3
"""Search quadratic invertible recodings of the learned unit-log state.

The translation family in :mod:`search_unit_log_mahler_shears` only tested

  a_i' = a_i XOR control.

The next elementary invertible maps over GF(2) are conditional
transvections:

  t = control AND a_source
  a_target' = a_target XOR t.

The source coordinate is unchanged, so the map is invertible for either
value of ``control``.  The appended fifth auxiliary is exactly ``t``.  An
optional control-dependent translation of any subset of the four coordinates
is composed with the transvection.  Every valid codebook is therefore fixed
in advance and coefficient feasibility remains an exact LP.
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
from scripts.search_unit_log_mahler_shears import lucas_correction


_CONTROLS = ("lucas", "old_carry", "carry")
_CONTEXT: dict[str, object] = {}


def _check(
    candidate: tuple[str, int, int, int]
) -> dict[str, object]:
  control_name, target_mask, source_mask, translation_mask = candidate
  graph = _CONTEXT["graph"]
  matrix = _CONTEXT["matrix"]
  valid = _CONTEXT["valid"]
  row_index = _CONTEXT["row_index"]
  old_labels = _CONTEXT["old_labels"]
  old_width = _CONTEXT["old_width"]
  target_exponent = _CONTEXT["target_exponent"]
  bound = _CONTEXT["bound"]
  timeout = _CONTEXT["timeout"]
  separation_batch = _CONTEXT["separation_batch"]
  zero_rows = []
  selected_codebook = []
  for original in graph:
    low = sum(original[bit] << bit for bit in range(old_width))
    z_high = original[old_width]
    width = old_width + 1
    e_high = original[width + old_width]
    exponent = sum(
      original[width + bit] << bit for bit in range(width)
    )
    lucas = lucas_correction(exponent, target_exponent)
    carry = z_high ^ e_high
    old_carry = carry ^ lucas
    control = {
      "lucas": lucas,
      "old_carry": old_carry,
      "carry": carry,
    }[control_name]
    labels = list(old_labels[low])
    source_parity = sum(
      labels[index]
      for index in range(len(labels))
      if (source_mask >> index) & 1
    ) & 1
    product = control & source_parity
    for index in range(len(labels)):
      if (target_mask >> index) & 1:
        labels[index] ^= product
    for index in range(len(labels)):
      if (translation_mask >> index) & 1:
        labels[index] ^= control
    labels.append(product)
    label_tuple = tuple(labels)
    zero_rows.append(row_index[(original, label_tuple)])
    selected_codebook.append((*original, *label_tuple))

  started = time.perf_counter()
  lower = np.where(valid, 0.0, 1.0)
  active: list[int] = []
  active_set: set[int] = set()
  rounds = 0
  result = None
  while True:
    remaining = timeout - (time.perf_counter() - started)
    if remaining <= 0:
      break
    result = linprog(
      np.zeros(matrix.shape[1]),
      A_ub=(-matrix[active] if active else None),
      b_ub=(-lower[active] if active else None),
      A_eq=matrix[zero_rows],
      b_eq=np.zeros(len(zero_rows)),
      bounds=(-bound, bound),
      method="highs",
      options={"time_limit": remaining},
    )
    rounds += 1
    if not result.success:
      break
    deficits = lower - matrix.dot(result.x)
    violated = np.flatnonzero(deficits > 1e-7)
    if not len(violated):
      break
    unseen = np.asarray([
      row for row in violated if int(row) not in active_set
    ], dtype=np.int64)
    if not len(unseen):
      break
    if len(unseen) > separation_batch:
      chosen = np.argpartition(
        deficits[unseen], -separation_batch
      )[-separation_batch:]
      unseen = unseen[chosen]
    additions = [int(row) for row in unseen]
    active.extend(additions)
    active_set.update(additions)

  success = bool(result is not None and result.success)
  if success:
    maximum_deficit = float(np.max(lower - matrix.dot(result.x)))
    success = maximum_deficit <= 1e-7
  else:
    maximum_deficit = None
  status = (
    "sat" if success
    else "unsat" if result is not None and result.status == 2
    else "timeout_or_error"
  )
  return {
    "control": control_name,
    "target_mask": target_mask,
    "source_mask": source_mask,
    "translation_mask": translation_mask,
    "status": status,
    "solver_status": int(result.status) if result is not None else 1,
    "solver_message": (
      str(result.message) if result is not None else "campaign timeout"
    ),
    "seconds": time.perf_counter() - started,
    "separation_rounds": rounds,
    "active_inequalities": len(active),
    "maximum_final_deficit": maximum_deficit,
    "coefficients": (
      [float(value) for value in result.x] if success else None
    ),
    "selected_auxiliary_codebook": (
      [list(row) for row in selected_codebook] if success else None
    ),
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("certificate", type=Path)
  parser.add_argument("--workers", type=int, default=1)
  parser.add_argument("--controls", default=",".join(_CONTROLS))
  parser.add_argument("--coefficient-bound", type=float, default=4096)
  parser.add_argument("--timeout", type=float, default=180)
  parser.add_argument("--separation-batch", type=int, default=4096)
  parser.add_argument(
    "--translation-masks",
    default="",
    help=(
      "comma-separated translation masks; empty means every mask for the "
      "old auxiliary width"
    ),
  )
  parser.add_argument("--output", type=Path)
  parser.add_argument("--resume-log", type=Path)
  parser.add_argument(
    "--general-rank-one",
    action="store_true",
    help=(
      "test every nonzero rank-one GF(2) transvection u,v with "
      "dot(u,v)=0 instead of only one source and one target coordinate"
    ),
  )
  args = parser.parse_args()
  controls = tuple(value for value in args.controls.split(",") if value)
  unknown = set(controls) - set(_CONTROLS)
  if unknown:
    parser.error(f"unknown controls: {', '.join(sorted(unknown))}")
  if args.workers < 1:
    parser.error("workers must be positive")
  if args.separation_batch < 1:
    parser.error("separation batch must be positive")

  payload = json.loads(args.certificate.read_text(encoding="utf-8"))
  base = next(
    attempt for attempt in payload["attempts"]
    if attempt.get("status") == "sat"
  )
  old_exponent = int(base["exponent"])
  target_exponent = old_exponent + 1
  old_width = old_exponent - 2
  width = old_width + 1
  old_auxiliaries = int(base["auxiliary_variables"])
  if old_auxiliaries < 2:
    parser.error("a transvection needs at least two old auxiliaries")
  translation_masks = (
    tuple(
      int(value, 0)
      for value in args.translation_masks.split(",") if value
    )
    if args.translation_masks else
    tuple(range(1 << old_auxiliaries))
  )
  if (
      not translation_masks
      or any(
        not 0 <= mask < 1 << old_auxiliaries
        for mask in translation_masks
      )
  ):
    parser.error("translation masks do not fit the old auxiliary width")
  rows = (
    base.get("selected_auxiliary_codebook")
    or base.get("zero_witnesses")
  )
  old_labels = {
    sum(row[bit] << bit for bit in range(old_width)):
    tuple(int(value) for value in row[-old_auxiliaries:])
    for row in rows
  }
  graph = _graph(target_exponent)
  graph_set = set(graph)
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
    "target_exponent": target_exponent,
    "bound": args.coefficient_bound,
    "timeout": args.timeout,
    "separation_batch": args.separation_batch,
  })

  results = []
  completed: set[tuple[str, int, int, int]] = set()
  if args.resume_log is not None and args.resume_log.exists():
    for line in args.resume_log.read_text(encoding="utf-8").splitlines():
      try:
        result = json.loads(line)
      except json.JSONDecodeError:
        continue
      required = {"control", "translation_mask", "status"}
      if not required <= set(result):
        continue
      if {"target_mask", "source_mask"} <= set(result):
        target_mask = int(result["target_mask"])
        source_mask = int(result["source_mask"])
      elif {"target", "source"} <= set(result):
        target_mask = 1 << int(result["target"])
        source_mask = 1 << int(result["source"])
        result["target_mask"] = target_mask
        result["source_mask"] = source_mask
      else:
        continue
      key = (
        str(result["control"]),
        target_mask,
        source_mask,
        int(result["translation_mask"]),
      )
      if key in completed:
        continue
      completed.add(key)
      results.append(result)
  if args.general_rank_one:
    transformations = tuple(
      (target_mask, source_mask)
      for target_mask in range(1, 1 << old_auxiliaries)
      for source_mask in range(1, 1 << old_auxiliaries)
      if ((target_mask & source_mask).bit_count() & 1) == 0
    )
  else:
    transformations = tuple(
      (1 << target, 1 << source)
      for target in range(old_auxiliaries)
      for source in range(old_auxiliaries)
      if source != target
    )
  candidates = tuple(
    (control, target_mask, source_mask, mask)
    for control in controls
    for target_mask, source_mask in transformations
    for mask in translation_masks
    if (control, target_mask, source_mask, mask) not in completed
  )
  if args.workers == 1:
    iterator = map(_check, candidates)
    pool = None
  else:
    if sys.platform == "win32":
      parser.error("--workers > 1 requires fork-capable Python")
    pool = multiprocessing.get_context("fork").Pool(args.workers)
    iterator = pool.imap_unordered(_check, candidates, chunksize=1)
  terminated = False
  try:
    for result in iterator:
      results.append(result)
      print(json.dumps({
        key: value for key, value in result.items()
        if key not in ("coefficients", "selected_auxiliary_codebook")
      }), flush=True)
      if result["status"] == "sat" and pool is not None:
        pool.terminate()
        terminated = True
        break
  finally:
    if pool is not None:
      if not terminated:
        pool.close()
      pool.join()
  output = {
    "base_exponent": old_exponent,
    "target_exponent": target_exponent,
    "semantic_family": (
      "general rank-one conditional GF(2) state transvection"
      if args.general_rank_one else
      "single-coordinate conditional GF(2) state transvection"
    ),
    "optional_translation": True,
    "translation_masks": list(translation_masks),
    "transformation_count": len(transformations),
    "candidate_count": (
      len(controls) * len(transformations) * len(translation_masks)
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

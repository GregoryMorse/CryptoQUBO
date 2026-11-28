#!/usr/bin/env python3
"""Search the parity-dependent Mahler lift of a unit-log QUBO codebook.

At an odd target exponent ``r`` the newly visible term in

  (5**e - 1)/4 = sum_k 4**(k-1) * C(e, k)

is the top-bit correction ``C(e, (r-1)/2) mod 2``.  Lucas' theorem makes
that correction the AND of the exponent bits selected by the binary digits
of ``(r-1)/2``.

The previous carry-controlled state-shear campaign did not include this
coordinate.  This script tests the smallest Mahler-aware family:

  a_i' = a_i XOR lucas     for any selected old-state coordinates,
  a_new = one simple Boolean form in lucas and the new z/e/carry bits.

Every candidate fixes the complete valid codebook, so coefficient
feasibility is an LP rather than a mixed-integer codebook search.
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


_FORMS = (
  "lucas",
  "old_carry",
  "z",
  "e",
  "carry",
  "old_carry_xor_lucas",
  "old_carry_and_lucas",
  "z_xor_lucas",
  "e_xor_lucas",
  "carry_xor_lucas",
  "z_and_lucas",
  "e_and_lucas",
  "carry_and_lucas",
  "z_and_old_carry",
  "e_and_old_carry",
)
_CONTROLS = ("lucas", "old_carry", "carry")
_CONTEXT: dict[str, object] = {}


def lucas_correction(exponent: int, target_exponent: int) -> int:
  """Return parity of the newly visible Mahler binomial coefficient."""
  if target_exponent % 2 == 0:
    return 0
  order = (target_exponent - 1) // 2
  return int((exponent & order) == order)


def _new_label(
    name: str,
    z: int,
    e: int,
    carry: int,
    lucas: int,
    old_carry: int,
) -> int:
  if name == "lucas":
    return lucas
  if name == "old_carry":
    return old_carry
  if name == "z":
    return z
  if name == "e":
    return e
  if name == "carry":
    return carry
  if name.startswith("old_carry_"):
    left = "old_carry"
    operation = name.removeprefix("old_carry_").split("_", 1)[0]
  else:
    parts = name.split("_")
    left, operation = parts[0], parts[1]
  value = {
    "z": z,
    "e": e,
    "carry": carry,
    "old_carry": old_carry,
  }[left]
  if operation == "xor":
    return value ^ lucas
  if operation == "and":
    right = old_carry if name.endswith("_old_carry") else lucas
    return value & right
  raise ValueError(f"unknown Mahler label form {name!r}")


def _check(candidate: tuple[str, str, int]) -> dict[str, object]:
  control_name, form, mask = candidate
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
    labels = tuple(
      bit ^ (control if (mask >> index) & 1 else 0)
      for index, bit in enumerate(old_labels[low])
    ) + (_new_label(
      form, z_high, e_high, carry, lucas, old_carry
    ),)
    zero_rows.append(row_index[(original, labels)])
    selected_codebook.append((*original, *labels))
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
    if not separation_batch:
      # A zero batch requests the legacy full model in one additional round.
      if len(active) == len(lower):
        break
      active = list(range(len(lower)))
      active_set = set(active)
      continue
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
      selected = np.argpartition(
        deficits[unseen], -separation_batch
      )[-separation_batch:]
      unseen = unseen[selected]
    additions = [int(row) for row in unseen]
    active.extend(additions)
    active_set.update(additions)
  success = bool(result is not None and result.success)
  if success:
    final_deficit = float(np.max(lower - matrix.dot(result.x)))
    success = final_deficit <= 1e-7
  else:
    final_deficit = None
  status = (
    "sat" if success
    else "unsat" if result is not None and result.status == 2
    else "timeout_or_error"
  )
  return {
    "control": control_name,
    "form": form,
    "shear_mask": mask,
    "status": status,
    "solver_status": int(result.status) if result is not None else 1,
    "solver_message": (
      str(result.message) if result is not None else "campaign timeout"
    ),
    "seconds": time.perf_counter() - started,
    "separation_rounds": rounds,
    "active_inequalities": len(active),
    "maximum_final_deficit": final_deficit,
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
  parser.add_argument("--coefficient-bound", type=float, default=4096)
  parser.add_argument("--timeout", type=float, default=300)
  parser.add_argument(
    "--separation-batch",
    type=int,
    default=4096,
    help="most-violated inequalities added per exact separation round",
  )
  parser.add_argument(
    "--forms",
    default=",".join(_FORMS),
    help="comma-separated appended-state forms",
  )
  parser.add_argument(
    "--controls",
    default=",".join(_CONTROLS),
    help="comma-separated old-state shear controls",
  )
  parser.add_argument("--output", type=Path)
  parser.add_argument(
    "--resume-log",
    type=Path,
    help="JSON-lines candidate log whose completed cases should be skipped",
  )
  args = parser.parse_args()
  forms = tuple(value for value in args.forms.split(",") if value)
  controls = tuple(value for value in args.controls.split(",") if value)
  unknown = set(forms) - set(_FORMS)
  if unknown:
    parser.error(f"unknown forms: {', '.join(sorted(unknown))}")
  unknown_controls = set(controls) - set(_CONTROLS)
  if unknown_controls:
    parser.error(
      f"unknown controls: {', '.join(sorted(unknown_controls))}"
    )
  if args.separation_batch < 0:
    parser.error("separation batch must be nonnegative")
  payload = json.loads(args.certificate.read_text(encoding="utf-8"))
  base = next(
    attempt for attempt in payload["attempts"]
    if attempt.get("status") == "sat"
  )
  old_exponent = int(base["exponent"])
  target_exponent = old_exponent + 1
  if target_exponent % 2 == 0:
    parser.error("the target must be an odd Mahler-term boundary")
  old_width = old_exponent - 2
  width = old_width + 1
  old_auxiliaries = int(base["auxiliary_variables"])
  rows = (
    base.get("selected_auxiliary_codebook")
    or base.get("zero_witnesses")
  )
  old_labels = {
    sum(row[bit] << bit for bit in range(old_width)):
    tuple(int(value) for value in row[-old_auxiliaries:])
    for row in rows
  }
  if set(old_labels) != set(range(1 << old_width)):
    raise ValueError("base certificate does not contain one label per input")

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
  completed: set[tuple[str, str, int]] = set()
  if args.resume_log is not None and args.resume_log.exists():
    for line in args.resume_log.read_text(encoding="utf-8").splitlines():
      try:
        result = json.loads(line)
      except json.JSONDecodeError:
        continue
      if not {"form", "shear_mask", "status"} <= set(result):
        continue
      control = str(result.get(
        "control", controls[0] if len(controls) == 1 else "lucas"
      ))
      key = (control, str(result["form"]), int(result["shear_mask"]))
      if key in completed:
        continue
      result["control"] = control
      completed.add(key)
      results.append(result)
  candidates = tuple(
    (control, form, mask)
    for control in controls
    for form in forms
    for mask in range(1 << old_auxiliaries)
    if (control, form, mask) not in completed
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
    "lucas_order": (target_exponent - 1) // 2,
    "semantic_family": (
      "Lucas-controlled invertible old-state shear plus one Mahler label"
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

#!/usr/bin/env python3
"""Alternating-LP search for compact binary-to-unit-log QUBOs.

The exact joint formulation must choose one auxiliary word for every valid
input.  This heuristic instead alternates between:

* a continuous LP minimizing the largest energy of the current witnesses,
  subject to global QUBO separation constraints; and
* assigning every valid input its minimum-energy auxiliary word.

Global constraints are generated lazily but exhaustively separated after
every solve.  A zero objective therefore gives a genuine floating-point
certificate; the selected codebook can then be exactified by the standard
unit-log tooling.  Failure remains heuristic and proves nothing.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import random
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_power_two_unit_log_qubo import _graph, _integerize, _verify


def _feature_array(variable_count: int) -> np.ndarray:
  row_count = 1 << variable_count
  words = np.arange(row_count, dtype=np.uint32)
  bits = np.column_stack([
    (words >> bit) & 1 for bit in range(variable_count)
  ]).astype(np.int8)
  columns = [bits]
  columns.extend(
    (bits[:, first:first + 1] * bits[:, second:second + 1])
    for first in range(variable_count)
    for second in range(first + 1, variable_count)
  )
  columns.append(np.ones((row_count, 1), dtype=np.int8))
  return np.hstack(columns)


def _original_word(original: tuple[int, ...]) -> int:
  return sum(bit << index for index, bit in enumerate(original))


def search(
    exponent: int,
    auxiliary_bits: int,
    *,
    coefficient_bound: float,
    restarts: int,
    steps: int,
    seed: int,
    separation_batch: int,
    initial_rows: int,
    timeout: float,
    threads: int,
    soft_memory_limit_gb: float,
    initial_auxiliary_words: list[int] | None = None,
    update_groups: int = 16,
    shake_groups: int = 2,
    sum_weight: float = 1e-4,
) -> dict[str, object]:
  try:
    import gurobipy as gp
  except ImportError as error:
    raise RuntimeError("gurobipy is required") from error
  started = time.monotonic()
  deadline = started + timeout
  width = exponent - 2
  original_bits = 2 * width
  variable_count = original_bits + auxiliary_bits
  auxiliary_count = 1 << auxiliary_bits
  original_count = 1 << original_bits
  row_count = 1 << variable_count
  features = _feature_array(variable_count)
  feature_count = features.shape[1]
  graph = _graph(exponent)
  graph_words = np.asarray([_original_word(row) for row in graph])
  valid_original = np.zeros(original_count, dtype=bool)
  valid_original[graph_words] = True
  row_words = np.arange(row_count, dtype=np.uint32)
  required = (
    ~valid_original[row_words & (original_count - 1)]
  ).astype(np.int8)
  domains = tuple(
    word + (
      np.arange(auxiliary_count, dtype=np.int32) << original_bits
    )
    for word in graph_words
  )
  generator = random.Random(seed)
  stride = max(1, row_count // initial_rows)
  initial_active = set(range(0, row_count, stride))
  # Always load every auxiliary word for the all-zero original.  This makes
  # the auxiliary-complement symmetry break numerically well conditioned.
  initial_active.update(int(row) for row in domains[0])
  best: dict[str, object] | None = None

  for restart in range(restarts):
    if time.monotonic() >= deadline:
      break
    selected = [
      int(
        domain[
          initial_auxiliary_words[group]
          if restart == 0 and initial_auxiliary_words is not None
          else (0 if group == 0 else generator.randrange(auxiliary_count))
        ]
      )
      for group, domain in enumerate(domains)
    ]
    active = set(initial_active)
    model = gp.Model("alternating_unit_log")
    model.Params.OutputFlag = 0
    model.Params.Method = 1
    model.Params.LPWarmStart = 2
    model.Params.Presolve = 0
    model.Params.NumericFocus = 1
    model.Params.Threads = threads
    model.Params.SoftMemLimit = soft_memory_limit_gb
    coefficient_lower = np.full(feature_count, -coefficient_bound)
    coefficient_upper = np.full(feature_count, coefficient_bound)
    # The all-zero graph row is normalized to the all-zero auxiliary word.
    # Its only active feature is the constant, so every exact certificate has
    # constant coefficient zero.  Fixing it removes the spurious E=1 fixed
    # point from the soft-zero relaxation without excluding any solution.
    coefficient_lower[-1] = 0
    coefficient_upper[-1] = 0
    coefficients = model.addMVar(
      feature_count,
      lb=coefficient_lower,
      ub=coefficient_upper,
      vtype=gp.GRB.CONTINUOUS,
      name="coefficient",
    )
    soft_zero = model.addMVar(
      len(graph),
      lb=np.zeros(len(graph)),
      ub=np.full(len(graph), coefficient_bound * feature_count),
      name="soft_zero",
    )
    maximum_soft_zero = model.addVar(
      lb=0,
      ub=coefficient_bound * feature_count,
      name="maximum_soft_zero",
    )
    model.addConstr(soft_zero <= maximum_soft_zero)
    model.setObjective(
      maximum_soft_zero + sum_weight * soft_zero.sum(),
      gp.GRB.MINIMIZE,
    )

    def add_global(rows: list[int]) -> None:
      if rows:
        index = np.asarray(rows, dtype=np.int64)
        model.addMConstr(
          features[index].astype(float),
          coefficients,
          gp.GRB.GREATER_EQUAL,
          required[index].astype(float),
        )

    add_global(sorted(active))
    selected_constraints = None
    previous_upper_bound = None
    for step in range(steps):
      if time.monotonic() >= deadline:
        break
      if selected_constraints is not None:
        for constraint in selected_constraints:
          model.remove(constraint)
        model.update()
      # Fix the all-zero input's selected auxiliary word to all zero.  This
      # loses no solutions because every auxiliary bit may be complemented.
      if selected[0] != 0:
        selected[0] = 0
      selected_constraints = [
        model.addConstr(
          features[row].astype(float) @ coefficients <= soft_zero[group]
        )
        for group, row in enumerate(selected)
      ]
      model.update()
      candidate = None
      while time.monotonic() < deadline:
        model.Params.TimeLimit = max(0.1, deadline - time.monotonic())
        model.optimize()
        if model.Status != gp.GRB.OPTIMAL:
          break
        candidate = np.asarray(coefficients.X)
        energies = features @ candidate
        violation = required - energies
        violated = np.flatnonzero(violation > 1e-7)
        if not len(violated):
          break
        unseen = np.asarray(
          [int(row) for row in violated if int(row) not in active],
          dtype=np.int64,
        )
        if not len(unseen):
          # Only already-enforced rows have tiny numerical residuals.
          break
        worst = unseen[
          np.argsort(violation[unseen])[-separation_batch:]
        ]
        new_rows = [int(row) for row in worst]
        if not new_rows:
          break
        active.update(new_rows)
        add_global(new_rows)
        model.update()
      if candidate is None or model.Status != gp.GRB.OPTIMAL:
        break
      minimum_rows = []
      minima = []
      improvements = []
      for group, domain in enumerate(domains):
        local = energies[domain]
        choice = int(np.argmin(local))
        minimum_rows.append(int(domain[choice]))
        minima.append(float(local[choice]))
        improvements.append(
          float(energies[selected[group]] - local[choice])
        )
      minimum_rows[0] = 0
      updated = selected[:]
      improving = [
        int(group) for group in np.argsort(improvements)[::-1]
        if improvements[int(group)] > 1e-7 and int(group) != 0
      ][:update_groups]
      for group in improving:
        updated[group] = minimum_rows[group]
      score = (
        round(max(minima), 8),
        round(sum(minima), 8),
        round(float(np.sum(soft_zero.X)), 8),
      )
      report = {
        "restart": restart,
        "step": step,
        "score": score,
        "soft_zero_sum": float(np.sum(soft_zero.X)),
        "maximum_soft_zero": float(maximum_soft_zero.X),
        "active_rows": len(active),
        "model_constraints": model.NumConstrs,
        "previous_upper_bound": previous_upper_bound,
        "next_upper_bound": float(sum(
          max(0.0, float(energies[row])) for row in updated
        )),
        "updated_groups": len(improving),
        "maximum_selected_dual": max(
          abs(float(constraint.Pi))
          for constraint in selected_constraints
        ),
        "seconds": time.monotonic() - started,
      }
      print(json.dumps(report), flush=True)
      if best is None or score < tuple(best["score"]):
        best = {
          **report,
          "selected_rows": minimum_rows,
          "floating_coefficients": candidate.tolist(),
        }
      if max(minima) <= 1e-7 and np.min(energies - required) >= -1e-7:
        integers = _integerize(candidate)
        verified, witnesses, message = _verify(
          exponent, auxiliary_bits, integers
        )
        return {
          "exponent": exponent,
          "auxiliary_variables": auxiliary_bits,
          "status": "sat" if verified else "floating_sat",
          "verification": message,
          "coefficients": list(integers),
          "maximum_absolute_coefficient": max(map(abs, integers)),
          "nonzero_coefficients": sum(value != 0 for value in integers),
          "selected_auxiliary_codebook": [
            list(graph[group] + tuple(
              (row >> (original_bits + bit)) & 1
              for bit in range(auxiliary_bits)
            ))
            for group, row in enumerate(minimum_rows)
          ],
          "zero_witnesses": [list(row) for row in witnesses],
          "search": "alternating-soft-zero-lp",
          "restart": restart,
          "step": step,
          "active_rows": len(active),
          "soft_zero_sum": float(np.sum(soft_zero.X)),
          "seconds": time.monotonic() - started,
        }
      if updated == selected:
        # At a fixed point, the selected-row duals identify the witness
        # constraints supporting the positive soft-zero optimum.  Move those
        # groups to their least-cost alternative instead of performing a
        # blind random shake.
        supported = sorted(
          range(1, len(domains)),
          key=lambda group: abs(float(selected_constraints[group].Pi)),
          reverse=True,
        )
        changed = 0
        for group in supported:
          alternatives = [
            int(row) for row in domains[group]
            if int(row) != selected[group]
          ]
          if not alternatives:
            continue
          updated[group] = min(
            alternatives, key=lambda row: float(energies[row])
          )
          changed += 1
          if changed >= shake_groups:
            break
      previous_upper_bound = float(sum(
        max(0.0, float(energies[row])) for row in updated
      ))
      selected = updated
  return {
    "exponent": exponent,
    "auxiliary_variables": auxiliary_bits,
    "status": "not_found",
    "best": best,
    "seconds": time.monotonic() - started,
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("exponent", type=int)
  parser.add_argument("--auxiliaries", type=int, required=True)
  parser.add_argument("--coefficient-bound", type=float, default=64)
  parser.add_argument("--restarts", type=int, default=20)
  parser.add_argument("--steps", type=int, default=30)
  parser.add_argument("--seed", type=int, default=1)
  parser.add_argument("--separation-batch", type=int, default=2048)
  parser.add_argument("--initial-rows", type=int, default=4096)
  parser.add_argument("--timeout", type=float, default=7200)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=16)
  parser.add_argument(
    "--update-groups",
    type=int,
    default=16,
    help="maximum witness groups reassigned after each LP",
  )
  parser.add_argument("--sum-weight", type=float, default=1e-4)
  parser.add_argument(
    "--randomize-input-residues",
    help="comma-separated z residues to randomize in the initial codebook",
  )
  parser.add_argument(
    "--randomize-modulus",
    type=int,
    default=32,
    help="modulus used by --randomize-input-residues",
  )
  parser.add_argument(
    "--shake-groups",
    type=int,
    default=2,
    help="dual-supported witness groups perturbed at a fixed point",
  )
  parser.add_argument("--initial-certificate", type=Path)
  parser.add_argument(
    "--initial-new-bit",
    choices=("zc", "zN", "Nc", "NN", "carry", "e2", "zero"),
    default="zc",
    help="semantic fifth-bit warm start when the certificate targets r-1",
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if args.update_groups < 1:
    parser.error("--update-groups must be positive")
  if args.shake_groups < 1:
    parser.error("--shake-groups must be positive")
  if args.sum_weight <= 0:
    parser.error("--sum-weight must be positive")
  initial_auxiliary_words = None
  if args.initial_certificate is not None:
    certificate = json.loads(
      args.initial_certificate.read_text(encoding="utf-8")
    )
    attempt = next((
      candidate for candidate in certificate["attempts"]
      if candidate.get("status") == "sat"
    ), None)
    diagnostic_rows = None
    if attempt is None:
      attempt = certificate["attempts"][0]
      best = attempt.get("best")
      if (
          attempt.get("status") != "not_found"
          or not best
          or "selected_rows" not in best
      ):
        parser.error("initial certificate has no usable codebook")
      diagnostic_rows = best["selected_rows"]
    prefix_exponent = int(attempt["exponent"])
    prefix_width = prefix_exponent - 2
    prefix_auxiliaries = int(attempt["auxiliary_variables"])
    if prefix_exponent not in {args.exponent - 1, args.exponent}:
      parser.error("initial certificate must target r or r-1")
    if prefix_auxiliaries > args.auxiliaries:
      parser.error("initial certificate has too many auxiliaries")
    if diagnostic_rows is not None:
      if prefix_exponent != args.exponent:
        parser.error("diagnostic codebook must target the requested exponent")
      labels = {
        value: int(row) >> (2 * prefix_width)
        for value, row in enumerate(diagnostic_rows)
      }
    else:
      rows = attempt.get(
        "selected_auxiliary_codebook", attempt.get("zero_witnesses")
      )
      labels = {
        sum(int(row[bit]) << bit for bit in range(prefix_width)):
        sum(
          int(row[2 * prefix_width + bit]) << bit
          for bit in range(prefix_auxiliaries)
        )
        for row in rows
      }
    width = args.exponent - 2
    graph = _graph(args.exponent)
    initial_auxiliary_words = []
    for value, original in enumerate(graph):
      low = value & ((1 << prefix_width) - 1)
      word = labels[low]
      if prefix_exponent < args.exponent:
        carry = original[prefix_width] ^ original[width + prefix_width]
        z_new = original[prefix_width]
        if args.initial_new_bit == "carry":
          new_bit = carry
        elif args.initial_new_bit == "e2":
          new_bit = original[width + 2]
        elif args.initial_new_bit == "zero":
          new_bit = 0
        else:
          z_literal = z_new ^ int(args.initial_new_bit[0] == "N")
          carry_literal = carry ^ int(args.initial_new_bit[1] == "N")
          new_bit = z_literal & carry_literal
        word |= new_bit << prefix_auxiliaries
      initial_auxiliary_words.append(word)
    if args.randomize_input_residues:
      if args.randomize_modulus < 1:
        parser.error("--randomize-modulus must be positive")
      try:
        residues = {
          int(value)
          for value in args.randomize_input_residues.split(",")
        }
      except ValueError:
        parser.error("invalid --randomize-input-residues")
      initializer = random.Random(args.seed)
      for value in range(len(initial_auxiliary_words)):
        if value % args.randomize_modulus in residues and value != 0:
          initial_auxiliary_words[value] = initializer.randrange(
            1 << args.auxiliaries
          )
  result = search(
    args.exponent,
    args.auxiliaries,
    coefficient_bound=args.coefficient_bound,
    restarts=args.restarts,
    steps=args.steps,
    seed=args.seed,
    separation_batch=args.separation_batch,
    initial_rows=args.initial_rows,
    timeout=args.timeout,
    threads=args.threads,
    soft_memory_limit_gb=args.soft_memory_limit_gb,
    initial_auxiliary_words=initial_auxiliary_words,
    update_groups=args.update_groups,
    shake_groups=args.shake_groups,
    sum_weight=args.sum_weight,
  )
  print(json.dumps(result), flush=True)
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
      json.dumps({"attempts": [result]}, indent=2) + "\n",
      encoding="utf-8",
    )


if __name__ == "__main__":
  main()

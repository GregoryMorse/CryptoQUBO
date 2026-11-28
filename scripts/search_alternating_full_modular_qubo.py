#!/usr/bin/env python3
"""Search full-field modular QUBOs by alternating LP and codebook updates.

The exact existential condition chooses one zero-energy raw representation
from every valid semantic fiber.  Solving all of those discrete choices in
one MIP is expensive.  This driver instead solves a continuous soft LP for a
current codebook, replaces every witness by the minimum-energy member of its
fiber, and repeats.  Global truth-table inequalities are added lazily.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
import math
import itertools
import os
from pathlib import Path
import random
import sys
import time

# Dense truth-table products must not silently create one BLAS pool per
# portfolio lane.  Gurobi has its own explicit thread control below.
for _thread_env in (
    "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
  os.environ.setdefault(_thread_env, "1")

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  find_disjoint_subcube_trade,
  qubo_energy,
  verify_existential_modular_multiplication_qubo,
)


def parse_basis(text: str) -> tuple[int, ...]:
  basis = tuple(int(value) for value in text.split(",") if value)
  if not basis:
    raise argparse.ArgumentTypeError("basis cannot be empty")
  return basis


def primitive_integer_coefficients(
    coefficients,
    denominator_limit: int = 1_000_000,
) -> tuple[int, ...]:
  rational = tuple(
    Fraction(float(value)).limit_denominator(denominator_limit)
    for value in coefficients
  )
  denominator = math.lcm(*(value.denominator for value in rational))
  integers = tuple(
    value.numerator * (denominator // value.denominator)
    for value in rational
  )
  divisor = math.gcd(*(abs(value) for value in integers))
  return (
    tuple(value // divisor for value in integers)
    if divisor > 1 else integers
  )


def active_face_integer_coefficients(
    coefficients, features, margins, selected_rows,
    *, tolerance: float = 1e-7,
) -> tuple[int, ...] | None:
  """Reconstruct an exact rational point on the LP's active face.

  The selected semantic representatives are exact zero equalities.  Rows that
  are numerically tight at their required margin identify the optimal face.
  SymPy solves this integer linear system exactly; free parameters are set to
  zero and the resulting rational vector is scaled to primitive integers.
  """
  import sympy as sp

  values = np.asarray(coefficients, dtype=np.float64)
  energies = features @ values
  selected = set(map(int, selected_rows))
  rows = sorted(selected | {
    int(row) for row in np.flatnonzero(
      np.abs(energies - margins) <= tolerance
    )
  })
  if not rows:
    return None
  matrix = sp.Matrix(features[rows].astype(int).tolist())
  rhs = sp.Matrix([
    0 if row in selected else int(margins[row]) for row in rows
  ])
  try:
    solution = sp.linsolve((matrix, rhs)).args[0]
  except (ValueError, IndexError):
    return None
  symbols = sorted(
    set().union(*(value.free_symbols for value in solution)),
    key=str,
  )
  substitutions = {}
  if symbols:
    zero = {symbol: 0 for symbol in symbols}
    base = np.asarray(
      [float(value.subs(zero)) for value in solution], dtype=np.float64,
    )
    directions = np.asarray([
      [float(sp.diff(value, symbol)) for symbol in symbols]
      for value in solution
    ], dtype=np.float64)
    parameters, *_ = np.linalg.lstsq(directions, values - base, rcond=None)
    substitutions = {
      symbol: sp.Rational(
        Fraction(float(parameter)).limit_denominator(1_000_000).numerator,
        Fraction(float(parameter)).limit_denominator(1_000_000).denominator,
      )
      for symbol, parameter in zip(symbols, parameters)
    }
  exact = tuple(sp.Rational(value.subs(substitutions)) for value in solution)
  denominator = math.lcm(*(int(value.q) for value in exact))
  integers = tuple(int(value * denominator) for value in exact)
  divisor = math.gcd(*(abs(value) for value in integers))
  return tuple(value // divisor for value in integers) if divisor > 1 else integers


def flat_to_modular_coefficients(
    coefficients, original_variables: int, auxiliary_bits: int,
) -> tuple[int, ...]:
  """Convert all-variable quadratic order to CryptoQUBO cache order."""
  coefficients = tuple(map(int, coefficients))
  total = original_variables + auxiliary_bits
  expected = total * (total + 1) // 2 + 1
  if len(coefficients) != expected:
    raise ValueError("flat coefficient vector has the wrong length")
  linear = coefficients[:total]
  pairs = {}
  cursor = total
  for first in range(total):
    for second in range(first + 1, total):
      pairs[first, second] = coefficients[cursor]
      cursor += 1
  result = list(linear[:original_variables])
  for first in range(original_variables):
    for second in range(first + 1, original_variables):
      result.append(pairs[first, second])
  for auxiliary in range(auxiliary_bits):
    state = original_variables + auxiliary
    for original in range(original_variables):
      result.append(pairs[original, state])
  result.extend(linear[original_variables:])
  for first in range(auxiliary_bits):
    for second in range(first + 1, auxiliary_bits):
      result.append(pairs[
        original_variables + first, original_variables + second
      ])
  result.append(coefficients[-1])
  return tuple(result)


def truth_table(
    problem: ExistentialModularMultiplicationProblem,
    auxiliary_bits: int = 0,
):
  total_variables = problem.n + auxiliary_bits
  row_count = 1 << total_variables
  raw = np.arange(row_count, dtype=np.uint64)
  shifts = np.arange(total_variables - 1, -1, -1, dtype=np.uint64)
  bits = ((raw[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  feature_count = total_variables * (total_variables + 1) // 2 + 1
  features = np.empty((row_count, feature_count), dtype=np.int8)
  features[:, :total_variables] = bits
  column = total_variables
  for first in range(total_variables):
    for second in range(first + 1, total_variables):
      features[:, column] = bits[:, first] * bits[:, second]
      column += 1
  features[:, column] = 1
  split = len(problem.left_basis)
  original = bits[:, :problem.n]
  left = (
    original[:, :split]
    @ np.asarray(problem.left_basis, dtype=np.int64)
  ) % problem.modulus
  right = (
    original[:, split:]
    @ np.asarray(problem.right_basis, dtype=np.int64)
  ) % problem.modulus
  valid = left * right % problem.modulus == problem.target
  margins = (~valid).astype(float)
  semantics = tuple(sorted({
    (int(left[row]), int(right[row]))
    for row in np.flatnonzero(valid)
  }))
  group_index = {semantic: index for index, semantic in enumerate(semantics)}
  groups: list[list[int]] = [[] for _semantic in semantics]
  for row in np.flatnonzero(valid):
    groups[group_index[(int(left[row]), int(right[row]))]].append(int(row))
  return bits, features, margins, semantics, tuple(
    np.asarray(group, dtype=np.int64) for group in groups
  )


def source_initial_codebook(
    problem,
    bits,
    groups,
    source_modulus: int | None,
    source_target: int,
) -> tuple[int, ...] | None:
  if source_modulus is None:
    return None
  source = load_modular_cache().get(
    (source_modulus, source_target % source_modulus, False)
  )
  if source is None:
    raise ValueError("source catalog entry is missing")
  if int(source[0]) + int(source[1]) != problem.n or source[7]:
    raise ValueError(
      "source and target need equal original width and zero auxiliaries"
    )
  coefficients = tuple(source[6])
  return tuple(
    min(
      map(int, group),
      key=lambda row: (
        qubo_energy(coefficients, tuple(map(int, bits[row])), ()),
        int(bits[row].sum()),
        row,
      ),
    )
    for group in groups
  )


def load_initial_certificate(path: Path) -> dict:
  """Load a standalone or one-record campaign certificate."""
  payload = json.loads(path.read_text(encoding="utf-8"))
  if str(payload.get("status", "")).lower() == "sat":
    return payload
  records = [
    record for record in payload.get("records", ())
    if str(record.get("status", "")).lower() == "sat"
  ]
  if len(records) != 1:
    raise ValueError("initial certificate must contain exactly one SAT record")
  record = dict(records[0])
  for name in (
      "modulus", "target", "left_basis", "right_basis", "auxiliary_bits",
  ):
    if name not in record and name in payload:
      record[name] = payload[name]
  return record


def certificate_initial_codebook(
    problem,
    bits,
    groups,
    certificate: dict,
) -> tuple[int, ...]:
  """Project a verified source chart into a same or one-coordinate lift.

  The source coefficients are used only to rank target representatives; all
  target coefficients remain free.  This avoids the bad minimum-Hamming basin
  while making no validity claim about the projected chart.
  """
  source_left = tuple(map(int, certificate["left_basis"]))
  source_right = tuple(map(int, certificate["right_basis"]))
  target_left = tuple(problem.left_basis)
  target_right = tuple(problem.right_basis)
  same = target_left == source_left and target_right == source_right
  left_lifted = (
    len(target_left) >= len(source_left)
    and target_left[:len(source_left)] == source_left
  )
  right_lifted = (
    len(target_right) >= len(source_right)
    and target_right[:len(source_right)] == source_right
  )
  # A compact successor may need a new coordinate on only one operand.  The
  # projection simply drops every new target coordinate, so symmetric and
  # asymmetric zero/one-coordinate lifts obey the same mapping.
  lifted = left_lifted and right_lifted and not same
  if not (same or lifted):
    raise ValueError(
      "initial certificate must match the target basis or basis prefixes"
    )
  coefficients = tuple(map(int, certificate.get(
    "modular_coefficients", certificate["coefficients"]
  )))
  auxiliary_count = int(certificate.get(
    "auxiliary_count", certificate.get("auxiliary_bits", 0)
  ))
  auxiliaries = tuple(
    itertools.product((0, 1), repeat=auxiliary_count)
  )
  target_left_width = len(target_left)
  target_auxiliary_count = bits.shape[1] - problem.n

  def projected(row: int) -> tuple[int, ...]:
    word = tuple(map(int, bits[row, :problem.n]))
    if same:
      return word
    return (
      word[:len(source_left)]
      + word[target_left_width:target_left_width + len(source_right)]
    )

  def score(row: int):
    original = projected(row)
    if target_auxiliary_count >= auxiliary_count:
      source_state = tuple(map(
        int, bits[row, problem.n:problem.n + auxiliary_count]
      ))
      energy = qubo_energy(coefficients, original, source_state)
    else:
      energy = min(
        qubo_energy(coefficients, original, auxiliary)
        for auxiliary in auxiliaries
      )
    return energy, int(bits[row].sum()), int(row)

  return tuple(min(map(int, group), key=score) for group in groups)


def repair_subcube_trades(
    problem,
    bits,
    semantics,
    groups,
    selected,
    *,
    limit: int,
    top_k: int,
    seed: int,
    source_modulus: int | None,
    source_target: int,
):
  """Break exact four-row quadratic trades before continuous optimization."""
  if limit <= 0:
    return tuple(selected), 0, False
  generator = random.Random(seed ^ 0x9E3779B9)
  source_coefficients = None
  if source_modulus is not None:
    source = load_modular_cache().get(
      (source_modulus, source_target % source_modulus, False)
    )
    if (
        source is not None
        and int(source[0]) + int(source[1]) == problem.n
        and not source[7]
    ):
      source_coefficients = tuple(source[6])
  selected = list(map(int, selected))
  seen = {tuple(selected)}
  for repair in range(limit):
    row_for_word = {
      tuple(map(int, bits[row, :problem.n])): group
      for group, row in enumerate(selected)
    }
    codebook = {
      semantic: tuple(map(int, bits[row, :problem.n]))
      for semantic, row in zip(semantics, selected)
    }
    trade = find_disjoint_subcube_trade(problem, codebook)
    if trade is None:
      return tuple(selected), repair, False
    implicated = list({
      row_for_word[tuple(map(int, word))]
      for word in trade.zero_rows
    })
    generator.shuffle(implicated)
    moves = []
    for group in implicated:
      alternatives = [int(row) for row in groups[group] if row != selected[group]]
      if source_coefficients is not None:
        alternatives.sort(key=lambda row: (
          qubo_energy(
            source_coefficients,
            tuple(map(int, bits[row, :problem.n])), ()
          ),
          int(bits[row].sum()),
          row,
        ))
      else:
        generator.shuffle(alternatives)
      for row in alternatives[:max(1, top_k)]:
        candidate = list(selected)
        candidate[group] = row
        state = tuple(candidate)
        if state not in seen:
          moves.append((group, row, state))
    if not moves:
      group = generator.choice(implicated)
      alternatives = [
        int(row) for row in groups[group] if row != selected[group]
      ]
      if not alternatives:
        return tuple(selected), repair, True
      row = generator.choice(alternatives)
      state = tuple(
        row if index == group else value
        for index, value in enumerate(selected)
      )
      moves.append((group, row, state))
    _group, _row, state = generator.choice(moves)
    selected = list(state)
    seen.add(state)
  codebook = {
    semantic: tuple(map(int, bits[row, :problem.n]))
    for semantic, row in zip(semantics, selected)
  }
  return (
    tuple(selected),
    limit,
    find_disjoint_subcube_trade(problem, codebook) is not None,
  )


def search(
    problem: ExistentialModularMultiplicationProblem,
    *,
    timeout: float,
    iterations: int,
    initial_rows: int,
    separation_batch: int,
    seed: int,
    threads: int,
    source_modulus: int | None,
    source_target: int,
    top_k: int,
    perturb_groups: int,
    trade_repairs: int,
    initial_certificate: dict | None,
    auxiliary_bits: int,
    positive_violation_is_infeasible: bool = False,
):
  import gurobipy as gp

  started = time.monotonic()
  deadline = started + timeout
  generator = random.Random(seed)
  bits, features, margins, semantics, groups = truth_table(
    problem, auxiliary_bits,
  )
  row_count, feature_count = features.shape
  selected = (
    certificate_initial_codebook(
      problem, bits, groups, initial_certificate,
    )
    if initial_certificate is not None else source_initial_codebook(
      problem, bits, groups, source_modulus, source_target
    ) if auxiliary_bits == 0 else None
  )
  if selected is None:
    selected = tuple(
      min(map(int, group), key=lambda row: (int(bits[row].sum()), row))
      for group in groups
    )
  selected, repair_count, trade_remaining = repair_subcube_trades(
    problem,
    bits,
    semantics,
    groups,
    selected,
    limit=trade_repairs,
    top_k=max(4, top_k),
    seed=seed,
    source_modulus=source_modulus,
    source_target=source_target,
  )

  model = gp.Model("alternating_full_modular_codebook")
  model.Params.OutputFlag = 0
  model.Params.Method = 1
  model.Params.LPWarmStart = 2
  model.Params.Threads = threads
  coefficients = model.addMVar(
    feature_count, lb=-gp.GRB.INFINITY, name="coefficient"
  )
  absolute = model.addMVar(feature_count, lb=0.0, name="absolute")
  model.addConstr(absolute >= coefficients)
  model.addConstr(absolute >= -coefficients)
  violation = model.addVar(lb=0.0, ub=1.0, name="worst_violation")
  # A tiny blended L1 weight was routinely discarded at solver tolerances,
  # producing primitive integer certificates with enormous denominators.  We
  # implement the lexicographic objective as two ordinary LP solves rather
  # than Gurobi's multi-objective interface because the latter does not expose
  # the Pi duals used by the codebook repair step.
  model.ModelSense = gp.GRB.MINIMIZE
  model.setObjective(violation)

  active: set[int] = set()

  def add_global_rows(rows):
    new_rows = tuple(int(row) for row in rows if int(row) not in active)
    if not new_rows:
      return
    chosen = np.asarray(new_rows, dtype=np.int64)
    model.addConstr(
      features[chosen].astype(float) @ coefficients + violation
      >= margins[chosen],
      name="global",
    )
    active.update(new_rows)

  stride = max(1, row_count // max(1, initial_rows))
  add_global_rows(range(0, row_count, stride))
  selection_constraints = []
  lex_constraint = None
  best = None
  seen: dict[tuple[int, ...], int] = {}
  history = [{
    "subcube_trade_repairs": repair_count,
    "subcube_trade_remaining": trade_remaining,
  }]

  for iteration in range(iterations):
    remaining = deadline - time.monotonic()
    if remaining <= 0:
      break
    for constraint in selection_constraints:
      model.remove(constraint)
    if lex_constraint is not None:
      model.remove(lex_constraint)
      lex_constraint = None
    model.update()
    model.setObjective(violation)
    add_global_rows(selected)
    selection_constraints = [
      model.addConstr(
        features[row].astype(float) @ coefficients == 0.0,
        name=f"selected_{group}",
      )
      for group, row in enumerate(selected)
    ]

    while True:
      remaining = deadline - time.monotonic()
      if remaining <= 0:
        break
      model.Params.TimeLimit = remaining
      model.optimize()
      if model.SolCount == 0:
        solver_status = int(model.Status)
        model.dispose()
        return None, selected, history, (
          "timeout" if solver_status == gp.GRB.TIME_LIMIT
          else "solver_failure"
        )
      optimum_violation = float(violation.X)
      if positive_violation_is_infeasible and optimum_violation > 1e-7:
        history.append({
          "iteration": iteration,
          "worst_global_violation": optimum_violation,
          "active_global_rows": len(active),
          "monotone_partial_lp_infeasible": True,
        })
        model.dispose()
        return None, selected, history, "infeasible"
      lex_constraint = model.addConstr(
        violation <= optimum_violation + 1e-9,
        name="lexicographic_violation_bound",
      )
      model.setObjective(absolute.sum())
      remaining = deadline - time.monotonic()
      if remaining <= 0:
        break
      model.Params.TimeLimit = remaining
      model.optimize()
      if model.SolCount == 0:
        solver_status = int(model.Status)
        model.dispose()
        return None, selected, history, (
          "timeout" if solver_status == gp.GRB.TIME_LIMIT
          else "solver_failure"
        )
      values = coefficients.X
      gaps = margins - features @ values
      violated = np.flatnonzero(gaps > float(violation.X) + 1e-7)
      new_rows = [
        int(row) for row in violated if int(row) not in active
      ]
      if not new_rows:
        break
      model.remove(lex_constraint)
      lex_constraint = None
      model.update()
      model.setObjective(violation)
      new_rows.sort(key=lambda row: gaps[row], reverse=True)
      add_global_rows(new_rows[:separation_batch])

    if model.SolCount == 0:
      break
    values = coefficients.X.copy()
    energies = features @ values
    dual_scores = tuple(
      abs(float(constraint.Pi)) for constraint in selection_constraints
    )
    minima = tuple(
      float(np.min(energies[group])) for group in groups
    )
    worst_violation = float(np.max(margins - energies))
    minimum = min(minima)
    history.append({
      "iteration": iteration,
      "worst_global_violation": worst_violation,
      "minimum_semantic_energy": minimum,
      "maximum_witness_dual": max(dual_scores),
      "nonzero_witness_duals": sum(
        score > 1e-9 for score in dual_scores
      ),
      "active_global_rows": len(active),
    })
    if best is None or (worst_violation, -minimum) < (best[0], best[1]):
      best = worst_violation, -minimum, values.copy(), selected
    if worst_violation <= 1e-7:
      model.dispose()
      return values, selected, history, "sat"

    ranked_groups = sorted(
      range(len(groups)),
      key=lambda group: (dual_scores[group], -minima[group]),
      reverse=True,
    )
    worst = set(ranked_groups[:max(1, perturb_groups)])
    next_selected = list(selected)
    for group_index in worst:
      group = groups[group_index]
      ranked = sorted(
        (int(row) for row in group if int(row) != selected[group_index]),
        key=lambda row: (
          float(energies[row]),
          int(bits[row].sum()),
          row,
        ),
      )
      if ranked:
        choice = generator.randrange(min(max(1, top_k), len(ranked)))
        next_selected[group_index] = ranked[choice]
    next_selected = tuple(next_selected)
    seen[next_selected] = seen.get(next_selected, 0) + 1
    if next_selected == selected or seen[next_selected] > 2:
      # Kick the worst fibers while retaining the LP-guided choices in all
      # others.  This is deterministic for a fixed seed.
      mutable = list(next_selected)
      count = max(1, perturb_groups)
      for group_index in ranked_groups[:count]:
        ranked = sorted(
          (
            int(row) for row in groups[group_index]
            if int(row) != selected[group_index]
          ),
          key=lambda row: (
            float(energies[row]),
            int(bits[row].sum()),
            row,
          ),
        )
        if ranked:
          mutable[group_index] = ranked[
            generator.randrange(min(max(2, top_k), len(ranked)))
          ]
      next_selected = tuple(mutable)
    selected = next_selected

  model.dispose()
  if best is None:
    return None, selected, history, "timeout"
  return best[2], best[3], history, "timeout"


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument(
    "--auxiliary-bits", type=int, default=0,
    help="free existential state bits included in the alternating codebook",
  )
  parser.add_argument("--left-basis", type=parse_basis, required=True)
  parser.add_argument("--right-basis", type=parse_basis)
  parser.add_argument("--timeout", type=float, default=1800.0)
  parser.add_argument("--iterations", type=int, default=200)
  parser.add_argument("--initial-rows", type=int, default=4096)
  parser.add_argument("--separation-batch", type=int, default=8192)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--threads", type=int, default=2)
  parser.add_argument("--source-modulus", type=int)
  parser.add_argument("--source-target", type=int, default=1)
  parser.add_argument(
    "--initial-certificate", type=Path,
    help="verified same-basis or one-coordinate source certificate",
  )
  parser.add_argument("--top-k", type=int, default=4)
  parser.add_argument("--perturb-groups", type=int, default=4)
  parser.add_argument(
    "--trade-repairs",
    type=int,
    default=1000,
    help="maximum exact subcube-trade repairs before the first LP",
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if args.auxiliary_bits < 0:
    parser.error("--auxiliary-bits must be nonnegative")
  right_basis = args.right_basis or args.left_basis
  problem = ExistentialModularMultiplicationProblem(
    args.modulus, args.target, args.left_basis, right_basis
  )
  initial_certificate = (
    load_initial_certificate(args.initial_certificate)
    if args.initial_certificate is not None else None
  )
  coefficients, selected, history, status = search(
    problem,
    timeout=args.timeout,
    iterations=args.iterations,
    initial_rows=args.initial_rows,
    separation_batch=args.separation_batch,
    seed=args.seed,
    threads=args.threads,
    source_modulus=args.source_modulus,
    source_target=args.source_target,
    top_k=args.top_k,
    perturb_groups=args.perturb_groups,
    trade_repairs=args.trade_repairs,
    initial_certificate=initial_certificate,
    auxiliary_bits=args.auxiliary_bits,
  )
  exact = ()
  witnesses = ()
  message = status
  if coefficients is not None and status == "sat":
    bits, features, margins, _semantics, _groups = truth_table(
      problem, args.auxiliary_bits,
    )
    candidates = (
      active_face_integer_coefficients(
        coefficients, features, margins, selected,
      ),
      primitive_integer_coefficients(coefficients),
    )
    for flat_candidate in candidates:
      if flat_candidate is None:
        continue
      candidate = flat_to_modular_coefficients(
        flat_candidate, problem.n, args.auxiliary_bits,
      )
      verified, message, witnesses = (
        verify_existential_modular_multiplication_qubo(
          problem, candidate, args.auxiliary_bits
        )
      )
      if verified:
        exact = candidate
        break
    if not exact:
      status = "rational_reconstruction_failure"
  payload = {
    "search": "alternating-full-field-codebook",
    "modulus": problem.modulus,
    "target": problem.target,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "original_bits": problem.n,
    "auxiliary_bits": args.auxiliary_bits,
    "status": status,
    "message": message,
    "seed": args.seed,
    "source_modulus": args.source_modulus,
    "initial_certificate": (
      str(args.initial_certificate) if args.initial_certificate else None
    ),
    "iterations_completed": len(history),
    "history": history,
    "continuous_coefficients": (
      list(map(float, coefficients)) if coefficients is not None else []
    ),
    "coefficients": list(exact),
    "zero_witnesses": list(witnesses),
  }
  serialized = json.dumps(payload, indent=2) + "\n"
  if args.output:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(serialized, encoding="utf-8")
    print(json.dumps({
      "status": status,
      "iterations": len(history),
      "best": history[-1] if history else None,
      "output": str(args.output),
    }))
  else:
    print(serialized, end="")


if __name__ == "__main__":
  main()

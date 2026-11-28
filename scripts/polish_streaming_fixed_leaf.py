#!/usr/bin/env python3
"""Polish a cached aux=0 leaf without materializing its full feature matrix.

A fixed semantic transversal gives a small coefficient-only LP/MILP.  Full
Boolean-cube constraints are separated in bounded chunks.  Every accepted
incumbent is checked with integer arithmetic; a timeout is never UNSAT, and
infeasibility of one fixed transversal does not exclude the radix pair.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from scripts.exactify_fixed_modular_candidate import qubo_energies


def features(words, width):
  words = np.asarray(words, dtype=np.uint64)
  bits = ((words[:, None] >> np.arange(width, dtype=np.uint64)) & 1).astype(np.int8)
  columns = [bits]
  for first in range(width):
    for second in range(first + 1, width):
      columns.append((bits[:, first] * bits[:, second])[:, None])
  columns.append(np.ones((len(words), 1), dtype=np.int8))
  return bits, np.concatenate(columns, axis=1)


def side_residues(basis, modulus):
  bits, _ = features(np.arange(1 << len(basis), dtype=np.uint64), len(basis))
  return bits @ np.asarray(basis, dtype=np.int64) % modulus


def thresholds(words, left_values, right_values, left_width, modulus, target,
               mode='product'):
  words = np.asarray(words, dtype=np.uint64)
  left = left_values[(words & ((1 << left_width) - 1)).astype(np.int64)]
  right = right_values[(words >> left_width).astype(np.int64)]
  if mode == 'product':
    return (left * right % modulus != target).astype(np.int8)
  if mode == 'square':
    return (left * left % modulus != right).astype(np.int8)
  raise ValueError('mode must be product or square')


def rational_integer_candidate(values, maximum=10**9):
  rationals = [Fraction(float(value)).limit_denominator(100_000) for value in values]
  scale = math.lcm(*(value.denominator for value in rationals))
  integers = tuple(value.numerator * (scale // value.denominator) for value in rationals)
  divisor = math.gcd(*integers)
  if divisor:
    integers = tuple(value // divisor for value in integers)
  if max(map(abs, integers), default=0) > maximum:
    return None
  return integers


def common_denominator_candidates(values, zero_matrix, maximum=10**9,
                                  denominator_limit=4096):
  """Recover small common-denominator LP vertices despite numeric drift.

  Independently approximating each coordinate can introduce unrelated huge
  denominators from solver noise.  Here the exact zero equations filter each
  rounded lattice candidate before the expensive exhaustive energy audit.
  These are candidates, never certificates, until that audit passes.
  """
  values = np.asarray(values, dtype=np.float64)
  zero_matrix = np.asarray(zero_matrix, dtype=np.int64)
  seen = set()
  for denominator in range(1, denominator_limit + 1):
    scaled = values * denominator
    if np.max(np.abs(scaled), initial=0) > maximum + 0.5:
      break
    candidate = np.rint(scaled).astype(np.int64)
    if np.any(zero_matrix @ candidate):
      continue
    divisor = math.gcd(*map(int, candidate))
    if divisor:
      candidate //= divisor
    result = tuple(map(int, candidate))
    if result not in seen:
      seen.add(result)
      yield result


def separate(coefficients, left, right, modulus, target, *, chunk=16384,
             batch=2048, exact=False, deadline=None, mode='product'):
  """Return violated rows and an exact certificate audit, using O(chunk*n^2) RAM."""
  width = int(math.log2(len(left))) + int(math.log2(len(right)))
  left_width = int(math.log2(len(left)))
  violations = []
  zeros = {}
  all_zero_words = []
  invalid_minimum = None
  minimum = None
  for start in range(0, 1 << width, chunk):
    if deadline is not None and time.monotonic() >= deadline:
      return None, {'status': 'verification_timeout'}
    words = np.arange(start, min(start + chunk, 1 << width), dtype=np.uint64)
    bits, matrix = features(words, width)
    required = thresholds(words, left, right, left_width, modulus, target, mode)
    energy = qubo_energies(bits, coefficients) if exact else matrix @ coefficients
    deficit = required - energy
    bad = np.flatnonzero(deficit > (0 if exact else 1e-7))
    if len(bad):
      chosen = bad if len(bad) <= batch else bad[np.argpartition(deficit[bad], -batch)[-batch:]]
      violations.extend((float(deficit[index]), int(words[index])) for index in chosen)
      violations = sorted(violations, reverse=True)[:batch]
    if exact:
      minimum = int(energy.min()) if minimum is None else min(minimum, int(energy.min()))
      invalid = energy[required != 0]
      if len(invalid):
        invalid_minimum = int(invalid.min()) if invalid_minimum is None else min(invalid_minimum, int(invalid.min()))
      for index in np.flatnonzero(energy == 0):
        word = int(words[index])
        all_zero_words.append(word)
        semantic = (int(left[word & ((1 << left_width) - 1)]), int(right[word >> left_width]))
        zeros.setdefault(semantic, word)
  audit = {'status': 'verified' if not violations else 'violated'}
  if exact:
    expected = ({(a, a * a % modulus) for a in set(map(int, left))}
                if mode == 'square' else
                {(a, b) for a in set(map(int, left)) for b in set(map(int, right)) if a * b % modulus == target})
    missing = expected - set(zeros)
    if missing:
      audit['status'] = 'missing_semantics'
    audit.update(minimum_energy=minimum, minimum_invalid_energy=invalid_minimum,
                 covered_semantics=len(zeros), missing_semantics=len(missing),
                 zero_states=len(all_zero_words), all_zero_words=all_zero_words,
                 witnesses=sorted((semantic, word) for semantic, word in zeros.items()))
  return [word for _deficit, word in violations], audit


def score(coefficients):
  return (max(map(abs, coefficients), default=0), sum(value != 0 for value in coefficients), sum(map(abs, coefficients)))


def physical_score(coefficients):
  """Production coefficient/NNZ/L1 priorities exclude the energy constant."""
  return score(tuple(coefficients)[:-1])


def constant_bound_multiplier(zero_words):
  if not zero_words:
    raise ValueError('an exact coverage zero is required to bound the constant')
  height = min(int(word).bit_count() for word in zero_words)
  return height * (height + 1) // 2


def solver_budget(phase_deadline, now, reserve):
  """Never deliberately spend the verification reserve inside optimize()."""
  return max(0.0, phase_deadline-now-reserve)


def audit_deadline(phase_deadline, now, reserve):
  """Keep a returned incumbent auditable despite solver/OS deadline jitter."""
  return max(phase_deadline, now+reserve)


def atomic_json(path, value):
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + '.tmp')
  temporary.write_text(json.dumps(value, indent=2) + '\n', encoding='utf-8')
  temporary.replace(path)


def polish(modulus, target, entry, output, *, timeout=180, threads=4, seed=0, lp_only=False):
  import gurobipy as gp

  if entry[7]:
    raise ValueError('this fixed-transversal lane requires aux=0')
  left_basis, right_basis = tuple(entry[2]), tuple(entry[3])
  width = len(left_basis) + len(right_basis)
  if width > 22:
    raise ValueError('streaming exhaustive audit is deliberately limited to 22 variables')
  left, right = side_residues(left_basis, modulus), side_residues(right_basis, modulus)
  if set(map(int, left)) != set(range(modulus)) or set(map(int, right)) != set(range(modulus)):
    raise ValueError('radices do not cover all residues')
  selected = {}
  for left_word, right_word, _ in entry[5]:
    semantic = (int(left[left_word]), int(right[right_word]))
    word = int(left_word) | (int(right_word) << len(left_basis))
    if semantic not in selected or (word.bit_count(), word) < (selected[semantic].bit_count(), selected[semantic]):
      selected[semantic] = word
  incumbent = tuple(map(int, entry[6]))
  _, audit = separate(incumbent, left, right, modulus, target, exact=True)
  if audit['status'] != 'verified':
    raise ValueError('source certificate failed the exhaustive integer audit')
  baseline = physical_score(incumbent)
  constant_multiplier = constant_bound_multiplier(list(selected.values()))
  if abs(incumbent[-1]) > constant_multiplier * baseline[0]:
    raise ValueError('source constant violates the exact anchor-zero bound')
  _, selected_features = features(sorted(selected.values()), width)
  if np.any(selected_features.astype(np.int64) @ np.asarray(incumbent, dtype=np.int64)):
    raise ValueError('cached zero witnesses are not zeros of the verified source')
  started = time.monotonic()
  deadline = started + timeout
  report = {'format': 'cryptoqubo.streaming-fixed-transversal.v1',
            'status': 'running', 'modulus': modulus, 'target': target,
            'left_basis': left_basis, 'right_basis': right_basis,
            'auxiliary_bits': 0, 'baseline_score': baseline,
            'selected_words': sorted(selected.values()),
            'attempts': [], 'score_excludes_constant': True,
            'constant_bound_multiplier_from_exact_anchor': constant_multiplier,
            'solver_incumbents_saved_before_verification': True,
            'LP_constraint_rows_carried_into_integer_phase': True}
  known = set()
  reserve = max(1.0, min(10.0, timeout * .15))
  report['verification_reserve_seconds'] = reserve

  def checkpoint():
    report.update(coefficients=incumbent, score=physical_score(incumbent),
                  max_abs_coefficient=physical_score(incumbent)[0],
                  nonzero_coefficients=physical_score(incumbent)[1],
                  coefficient_l1=physical_score(incumbent)[2], verification=audit,
                  seconds=time.monotonic() - started)
    atomic_json(output, report)

  checkpoint()
  report['lp_only'] = lp_only
  for integer in ((False,) if lp_only else (False, True)):
    phase_deadline = deadline if lp_only or integer else min(
        deadline, time.monotonic() + timeout * .35)
    model = gp.Model('streaming_fixed_leaf')
    model.Params.OutputFlag = 0
    model.Params.Threads = threads
    model.Params.Seed = seed
    model.Params.SoftMemLimit = 3.0
    model.Params.Method = 1
    if integer:
      model.Params.MIPFocus = 1
    bound = physical_score(incumbent)[0]
    coefficient_bounds = np.full(len(incumbent), bound, dtype=float)
    coefficient_bounds[-1] = constant_multiplier * bound
    q = model.addMVar(len(incumbent), lb=-coefficient_bounds, ub=coefficient_bounds,
                     vtype=gp.GRB.INTEGER if integer else gp.GRB.CONTINUOUS)
    maximum = model.addVar(lb=0, ub=bound, vtype=gp.GRB.INTEGER if integer else gp.GRB.CONTINUOUS)
    model.addConstr(q[:-1] <= maximum)
    model.addConstr(q[:-1] >= -maximum)
    model.setObjective(maximum, gp.GRB.MINIMIZE)
    model.addMConstr(selected_features.astype(float), q, gp.GRB.EQUAL, np.zeros(len(selected)))
    active = set()

    def add_rows(words):
      new = sorted(set(map(int, words)) - active)
      if not new:
        return
      active.update(new)
      known.update(new)
      report['known_constraint_words'] = sorted(active)
      _, matrix = features(new, width)
      rhs = thresholds(new, left, right, len(left_basis), modulus, target)
      model.addMConstr(matrix.astype(float), q, gp.GRB.GREATER_EQUAL, rhs.astype(float))

    add_rows(known | set(map(int, np.linspace(0, (1 << width)-1, min(2048, 1 << width), dtype=np.uint64))))
    model.update()
    if integer:
      q.Start = np.asarray(incumbent, dtype=float)
      maximum.Start = bound
      model.update()
    rounds = 0
    attempt = {'integer': integer, 'status': 'unknown', 'initial_active_rows': len(active)}
    if integer:
      attempt['complete_verified_MIP_start_supplied_after_rows'] = bool(
          np.array_equal(q.Start, np.asarray(incumbent)) and maximum.Start == bound)
      if not attempt['complete_verified_MIP_start_supplied_after_rows']:
        raise ValueError('complete catalog MIP start was not received')
    try:
      while time.monotonic() < phase_deadline:
        remaining = solver_budget(phase_deadline, time.monotonic(), reserve)
        if remaining <= .01:
          break
        model.Params.TimeLimit = remaining
        if integer:
          q.Start = np.asarray(incumbent, dtype=float)
          maximum.Start = physical_score(incumbent)[0]
        model.optimize()
        attempt.update(solver_status=int(model.Status), active_rows=len(active), rounds=rounds,
                       solver_solutions=int(model.SolCount), solver_runtime_seconds=float(model.Runtime))
        if model.Status == gp.GRB.INFEASIBLE:
          # A valid source guarantees feasibility for this fixed codebook.
          raise AssertionError('fixed-transversal model excluded its verified incumbent')
        if not model.SolCount:
          break
        values = np.asarray(q.X, dtype=np.float64)
        attempt.update(last_solver_coefficients=values.tolist(), last_solver_maximum=float(maximum.X),
                       incumbent_saved_before_verification=True)
        # A TIME_LIMIT may return a useful incumbent. Save it before doing any
        # deadline check, then allow a separately reserved verification pass.
        report['last_unverified_solver_point'] = dict(integer=integer, coefficients=values.tolist(),
                                                       maximum=float(maximum.X), requires_verification=True)
        checkpoint()
        verification_deadline = audit_deadline(phase_deadline, time.monotonic(), reserve)
        bad, fractional_audit = separate(values, left, right, modulus, target, deadline=verification_deadline)
        if bad is None:
          break
        if bad:
          add_rows(bad)
          rounds += 1
          checkpoint()
          continue
        attempt['continuous_coefficients'] = values.tolist()
        candidates = [tuple(map(lambda x: int(round(x)), values))] if integer else common_denominator_candidates(
            values, selected_features, maximum=max(1, constant_multiplier) * physical_score(incumbent)[0])
        for candidate in candidates:
          if physical_score(candidate) >= physical_score(incumbent):
            continue
          _, exact_audit = separate(candidate, left, right, modulus, target, exact=True, deadline=verification_deadline)
          if exact_audit['status'] == 'verified' and physical_score(candidate) < physical_score(incumbent):
            incumbent, audit = candidate, exact_audit
            print(json.dumps({'event': 'verified_improvement', 'modulus': modulus, 'score': physical_score(incumbent), 'integer': integer}), flush=True)
            checkpoint()
            break
          if time.monotonic() >= verification_deadline:
            break
        attempt['status'] = 'integer_incumbent_screened' if integer else 'lp_feasible'
        attempt['continuous_maximum'] = float(maximum.X)
        break
    finally:
      report['attempts'].append(attempt)
      model.dispose()
      checkpoint()
  report['status'] = 'sat'
  report['improved'] = physical_score(incumbent) < baseline
  checkpoint()
  return report


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument('modulus', type=int)
  parser.add_argument('--target', type=int, default=1)
  parser.add_argument('--cache', type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument('--timeout', type=float, default=180)
  parser.add_argument('--threads', type=int, default=4)
  parser.add_argument('--seed', type=int, default=0)
  parser.add_argument('--lp-only', action='store_true',
                      help='retain a fully checked continuous point for targeted integer recovery')
  parser.add_argument('--output', type=Path, required=True)
  args = parser.parse_args()
  if args.timeout <= 0 or args.threads < 1:
    parser.error('timeout and threads must be positive')
  entries = load_modular_cache(args.cache)
  polish(args.modulus, args.target, entries[(args.modulus, args.target, False)],
         args.output, timeout=args.timeout, threads=args.threads, seed=args.seed,lp_only=args.lp_only)


if __name__ == '__main__':
  main()

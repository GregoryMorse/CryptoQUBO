#!/usr/bin/env python3
"""Continuous energy descent over existential square representatives.

Unlike a hard fixed-zero chart, every LP stays feasible (constant energy one
is a control). Invalid words have energy >=1 and all valid words have energy
>=0. Minimize the sum of energies of one representative per residue, then
move representatives to lower-energy members of their fibers. Zero objective
is sufficient for a complete separator; positive local minima are NOT UNSAT.
Restarts/perturbations are heuristic, and integer audits gate every result.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.polish_streaming_fixed_leaf import atomic_json, common_denominator_candidates
from scripts.probe_compact_square_radices import exact_certificate, square_table
from scripts.probe_fixed_chart_basis_pairs import selected_rows
from scripts.probe_seeded_square_extensions import seed_scores
from scripts.search_alternating_full_modular_qubo import active_face_integer_coefficients
from scripts.complete_partial_square_certificate import complete_square_point
from scripts.probe_square_chart_exchanges import separated_lp


def objective_row(matrix, selected, weights=None):
  rows = matrix[np.asarray(selected, dtype=np.int64)]
  if weights is None:
    return rows.sum(axis=0, dtype=np.int64)
  weights = np.asarray(weights, dtype=float)
  if len(weights) != len(selected) or np.any(weights <= 0):
    raise ValueError('each semantic objective weight must be positive')
  return weights @ rows


def lower_energy_chart(groups, energies):
  return selected_rows(groups, energies)


def objective_constraint_rows(selected, margins, active):
  """Keep every positively weighted objective term bounded below by zero.

  With free coefficients, an incomplete inequality set can otherwise make
  the restricted LP unbounded. These are original valid-word inequalities,
  not a coefficient box or an extra restriction on the complete problem.
  """
  rows = tuple(dict.fromkeys(map(int, selected)))
  if any(row < 0 or row >= len(margins) or margins[row] != 0 for row in rows):
    raise ValueError('every objective representative must be semantically valid')
  return tuple(row for row in rows if row not in active)


def coverage_weights(minima, epsilon=0.05):
  """Positive log-sum majorization weights favor collective zero coverage.

  This heuristic changes the energy objective, not the admissible QUBOs.
  No partial point becomes SAT merely because it has many zero fibers.
  """
  minima = np.asarray(minima, dtype=float)
  if epsilon <= 0 or np.any(minima < -1e-6) or not np.all(np.isfinite(minima)):
    raise ValueError('finite nonnegative fiber minima and positive epsilon are required')
  return 1.0 / (epsilon + np.maximum(minima, 0.0))


def search(modulus, left, right, *, source, timeout=30, iterations=200, threads=4, seed=0,
           omit_zero_fiber=False, maximum_original_variables=14, lazy_rows=False,
           reweight_mode='random'):
  import gurobipy as gp

  # This lane deliberately remains small; full-matrix LPs are not used for
  # the larger catalog, where streaming separation is required instead.
  if maximum_original_variables not in (14,15):
    raise ValueError('the bounded dense lane allows only fourteen or fifteen variables')
  if len(left) + len(right) > maximum_original_variables:
    raise ValueError('descent exceeds the explicitly selected dense variable limit')
  if reweight_mode not in ('random','coverage'):
    raise ValueError('reweight mode must be random or coverage')
  bits, matrix, margins, groups = square_table(modulus, left, right)
  starts = [selected_rows(groups, scores)
            for _name, scores in seed_scores(bits, source, len(left), 8)]
  rng = np.random.default_rng(seed)
  selected = starts[0]
  started = time.monotonic()
  history = []
  seen = {}
  restart = 0
  objective_weights = np.ones(len(groups), dtype=float)
  required_indices = np.arange(1 if omit_zero_fiber else 0, len(groups))
  model = gp.Model('square_transversal_energy_descent')
  model.Params.OutputFlag = 0
  model.Params.Threads = threads
  model.Params.Method = 1
  model.Params.LPWarmStart = 2
  model.Params.SoftMemLimit = 3.0
  model.Params.FeasibilityTol = 1e-9
  model.Params.Seed = seed
  q = model.addMVar(matrix.shape[1], lb=-gp.GRB.INFINITY, name='q')
  active = set()
  if lazy_rows:
    invalid = np.flatnonzero(margins == 1)
    active.update(map(int, invalid[:64]))
    initial_rows = list(sorted(active))
    model.addMConstr(matrix[initial_rows], q, gp.GRB.GREATER_EQUAL,
                     margins[initial_rows].astype(float))
  else:
    model.addMConstr(matrix.astype(float), q, gp.GRB.GREATER_EQUAL, margins.astype(float))
  certificate = None
  best = float('inf')
  best_point = None
  best_coverage_quality = None
  try:
    for iteration in range(iterations):
      remaining = timeout - (time.monotonic() - started)
      if remaining <= 0:
        break
      model.Params.TimeLimit = remaining
      objective_selected = np.asarray(selected)[required_indices]
      if lazy_rows:
        rows = objective_constraint_rows(objective_selected, margins, active)
        if rows:
          model.addMConstr(matrix[list(rows)], q, gp.GRB.GREATER_EQUAL,
                           margins[list(rows)].astype(float))
          active.update(rows)
      model.setObjective(objective_row(matrix, objective_selected, objective_weights[required_indices]) @ q,
                         gp.GRB.MINIMIZE)
      separation = {}
      if lazy_rows:
        separation = separated_lp(model, q, matrix, margins, active, started + timeout)
        if not separation['full_cube_feasible']:
          break  # A subset-feasible/timeout point never enters the fiber census.
      else:
        model.optimize()
        if not model.SolCount:
          break
      values = np.asarray(q.X, dtype=float)
      energies = matrix @ values
      if np.max(margins - energies) > 1e-6:
        break  # Numerically invalid LP point is never a seed certificate.
      minima = np.asarray([np.min(energies[group]) for group in groups])
      score = float(minima[required_indices].sum())
      best = min(best, score)
      zero_fibers = int(np.count_nonzero(np.abs(minima) <= 1e-7))
      coverage_quality = (-zero_fibers,score)
      if best_coverage_quality is None or coverage_quality < best_coverage_quality:
        best_coverage_quality = coverage_quality
        best_point = {'continuous_coefficients': list(map(float, values)),
                      'selected_words': list(lower_energy_chart(groups, energies)),
                      'fiber_minima': list(map(float, minima)),
                      'approximately_zero_fibers': zero_fibers,
                      'sum_required_fiber_minima': score,
                      'iteration': iteration}
      history.append({'iteration': iteration, 'solver_status': int(model.Status),
                      'sum_fiber_minima': float(minima.sum()), 'sum_required_fiber_minima': score,
                      'largest_fiber_minimum': float(minima.max()),
                      'approximately_zero_fibers': zero_fibers,
                      'energy_spread': float(energies.max() - energies.min()),
                      'restart': restart, **separation})
      if omit_zero_fiber and np.max(np.abs(minima[required_indices])) <= 1e-7:
        try:
          certificate = complete_square_point(modulus, left, right,
              {'continuous_coefficients': list(map(float, values)),
               'selected_words': list(lower_energy_chart(groups, energies)),
               'fiber_minima': list(map(float, minima))}, maximum_auxiliaries=1)
        except (ValueError, AssertionError):
          # A floating partial point is never cataloged without recovery and
          # exhaustive integer verification of its complete relation.
          certificate = None
        if certificate:
          break
      if np.max(np.abs(minima)) <= 1e-7:
        selected = lower_energy_chart(groups, energies)
        candidates = common_denominator_candidates(values, matrix[list(selected)], denominator_limit=256)
        for candidate in candidates:
          certificate = exact_certificate(modulus, left, right, candidate, 'square-LP-energy-descent')
          if certificate:
            break
        if certificate is None:
          candidate = active_face_integer_coefficients(values, matrix, margins, selected)
          if candidate is not None:
            certificate = exact_certificate(modulus, left, right, candidate, 'square-LP-energy-descent')
        if certificate:
          break
      next_selected = lower_energy_chart(groups, energies)
      seen[next_selected] = seen.get(next_selected, 0) + 1
      if reweight_mode == 'coverage':
        objective_weights = coverage_weights(minima)
      if next_selected == selected or seen[next_selected] > 1:
        restart += 1
        # Uniform objectives on rejected charts often have the constant-one
        # optimum, leaving no energy gradient for representative repair.
        # Positive, nonuniform semantic weights expose a different cone face;
        # they preserve the zero-objective sufficiency condition exactly.
        perturbation = np.exp(rng.uniform(-3, 3, size=len(groups)))
        objective_weights = (perturbation if reweight_mode == 'random'
                             else objective_weights * perturbation)
        # Preserve most LP-guided choices; perturb only the unsatisfied fibers.
        if restart % 5 == 0:
          next_selected = starts[(restart // 5) % len(starts)]
        else:
          mutable = list(next_selected)
          ranked_groups = required_indices[np.argsort(-minima[required_indices])]
          changed = 0
          for group_index in ranked_groups:
            alternatives = [int(row) for row in groups[int(group_index)]
                            if int(row) != mutable[int(group_index)]]
            alternatives.sort(key=lambda row: energies[row])
            if alternatives:
              mutable[int(group_index)] = alternatives[int(rng.integers(min(4, len(alternatives))))]
              changed += 1
            if changed >= 2 + restart % 3:
              break
          next_selected = tuple(mutable)
      selected = next_selected
  finally:
    model.dispose()
  return certificate, {'status': 'sat' if certificate else 'unknown',
                        'lazy_rows': lazy_rows, 'coefficients_unbounded': True,
                        'reweight_mode': reweight_mode,
                        'best_point_priority': 'zero-fiber-coverage-then-residual-energy',
                        'active_rows': len(active) if lazy_rows else len(matrix),
                        'objective_scope': 'nonzero-inputs-with-verified-completion' if omit_zero_fiber else 'all-inputs',
                        'seconds': time.monotonic() - started,
                        'best_sum_fiber_minima': best if history else None,
                        'best_point': best_point,
                        'iterations': len(history), 'history': history}


def repair_candidate_rows(groups, energies, released=()):
  """Keep all incumbent zeros in covered fibers; reopen uncovered/released."""
  result = []
  for index, group in enumerate(groups):
    zeros = group[np.abs(energies[group]) <= 1e-7]
    result.append(group if index in released or not len(zeros) else zeros)
  return tuple(result)


def repair_point(modulus, left, right, point, *, timeout=45, threads=4,
                 release_groups=0, coefficient_cap=4096, omit_zero_fiber=False):
  """Small selector MILP around a full-constraint, nearly covered LP point."""
  import gurobipy as gp

  if len(left) + len(right) > 14:
    raise ValueError('repair lane is limited to fourteen variables')
  bits, matrix, margins, groups = square_table(modulus, left, right)
  energies = matrix @ np.asarray(point['continuous_coefficients'])
  missing = [index for index, group in enumerate(groups)
             if np.min(np.abs(energies[group])) > 1e-7]
  full_missing = list(missing)
  if omit_zero_fiber:
    missing = [index for index in missing if index != 0]
  if not missing:
    if omit_zero_fiber:
      try:
        complete = complete_square_point(modulus, left, right, point, maximum_auxiliaries=1)
        return complete, {'status': 'sat', 'missing_fibers': full_missing,
                          'scope': 'nonzero-inputs-with-verified-completion'}
      except (ValueError, AssertionError):
        return None, {'status': 'exactification_failed'}
    return None, {'status': 'already_covered_continuously'}
  # Reopen a small neighboring context, chosen by Hamming distance to the
  # missing groups' best representatives. This remains a restricted search.
  missing_words = [int(groups[index][np.argmin(energies[groups[index]])]) for index in missing]
  ranked_covered = sorted((index for index in range(len(groups)) if index not in missing
                          and not (omit_zero_fiber and index == 0)),
      key=lambda index: min((int(point['selected_words'][index]) ^ word).bit_count()
                            for word in missing_words))
  released = ranked_covered[:release_groups]
  candidate_groups = repair_candidate_rows(groups, energies, released)
  model = gp.Model('near_covered_square_chart_repair')
  model.Params.OutputFlag = 0
  model.Params.Threads = threads
  model.Params.TimeLimit = timeout
  model.Params.MIPFocus = 1
  model.Params.SolutionLimit = 1
  model.Params.SoftMemLimit = 3.0
  model.Params.NumericFocus = 3
  q = model.addMVar(matrix.shape[1], lb=-coefficient_cap, ub=coefficient_cap, name='q')
  model.addMConstr(matrix.astype(float), q, gp.GRB.GREATER_EQUAL, margins.astype(float))
  selectors = []
  for group_index, group in enumerate(candidate_groups):
    if omit_zero_fiber and group_index == 0:
      selectors.append(None)
      continue
    if len(group) == 1:
      model.addConstr(matrix[int(group[0])].astype(float) @ q == 0)
      selectors.append(None)
    else:
      select = model.addMVar(len(group), vtype=gp.GRB.BINARY, name=f'fiber_{group_index}')
      model.addConstr(select.sum() == 1)
      for index, row in enumerate(group):
        model.addGenConstrIndicator(select[index], True,
                                   matrix[int(row)].astype(float) @ q == 0)
      selectors.append(select)
  model.setObjective(0.0, gp.GRB.MINIMIZE)
  started = time.monotonic()
  certificate = None
  try:
    model.optimize()
    diagnostic = {'status': 'unknown', 'solver_status': int(model.Status),
                  'missing_fibers': missing, 'released_fibers': released,
                  'scope': 'nonzero-inputs-with-verified-completion' if omit_zero_fiber else 'all-inputs',
                  'selector_count': sum(len(group) for index, group in enumerate(candidate_groups)
                                        if len(group) > 1 and not (omit_zero_fiber and index == 0)),
                  'coefficient_cap': coefficient_cap}
    if model.Status == gp.GRB.INFEASIBLE:
      diagnostic['status'] = 'restricted_repair_infeasible'
    if model.SolCount:
      values = np.asarray(q.X)
      if omit_zero_fiber:
        exact_energies = matrix @ values
        try:
          certificate = complete_square_point(modulus, left, right,
              {'continuous_coefficients': list(map(float, values)),
               'selected_words': list(lower_energy_chart(groups, exact_energies)),
               'fiber_minima': [float(exact_energies[group].min()) for group in groups]},
              maximum_auxiliaries=1)
        except (ValueError, AssertionError):
          certificate = None
        diagnostic['status'] = 'sat' if certificate else 'exactification_failed'
        diagnostic['seconds'] = time.monotonic() - started
        return certificate, diagnostic
      selected = tuple(int(group[0]) if select is None else int(group[int(np.argmax(select.X))])
                       for group, select in zip(candidate_groups, selectors))
      for candidate in common_denominator_candidates(values, matrix[list(selected)], denominator_limit=256):
        certificate = exact_certificate(modulus, left, right, candidate, 'near-covered-square-chart-repair')
        if certificate:
          break
      if certificate is None:
        candidate = active_face_integer_coefficients(values, matrix, margins, selected)
        if candidate is not None:
          certificate = exact_certificate(modulus, left, right, candidate, 'near-covered-square-chart-repair')
      diagnostic['status'] = 'sat' if certificate else 'exactification_failed'
    diagnostic['seconds'] = time.monotonic() - started
  finally:
    model.dispose()
  return certificate, diagnostic


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument('pairs', type=Path)
  parser.add_argument('--seed-certificate', type=Path, required=True)
  parser.add_argument('--seconds-per-pair', type=float, default=30)
  parser.add_argument('--maximum-pairs', type=int, default=8)
  parser.add_argument('--iterations', type=int, default=200)
  parser.add_argument('--threads', type=int, default=4)
  parser.add_argument('--append-input-digit', type=int,
                      help='one additional redundant input coordinate, not an auxiliary')
  parser.add_argument('--repair-seconds', type=float, default=0)
  parser.add_argument('--release-zero-groups', type=int, default=0)
  parser.add_argument('--omit-zero-fiber', action='store_true',
                      help='search the nonzero square curve, then verify a full <=1-auxiliary completion')
  parser.add_argument('--maximum-original-variables',type=int,default=14,choices=(14,15),
                      help='explicit bounded opt-in for a fifteen-variable dense matrix; default fourteen')
  parser.add_argument('--lazy-rows', action='store_true',
                      help='generate globally valid inequalities on demand without bounding coefficients')
  parser.add_argument('--reweight-mode', choices=('random','coverage'),default='random',
                      help='coverage uses iteratively reweighted log-sum descent with plateau perturbations')
  parser.add_argument('--output', type=Path, required=True)
  args = parser.parse_args()
  if min(args.seconds_per_pair, args.maximum_pairs, args.iterations, args.threads) <= 0:
    parser.error('budgets must be positive')
  if args.repair_seconds < 0 or args.release_zero_groups < 0:
    parser.error('repair budgets must be nonnegative')
  data = json.loads(args.pairs.read_text())
  if args.append_input_digit is not None and not 0 < args.append_input_digit < data['modulus']:
    parser.error('extra radix digit must lie strictly between zero and the modulus')
  source = json.loads(args.seed_certificate.read_text())
  if not exact_certificate(source['modulus'], source['left_basis'], source['right_basis'],
                           source['coefficients'], 'descent-seed-audit'):
    raise ValueError('seed failed exact verification')
  report = {'format': 'cryptoqubo.compact-square-probe.v1', 'status': 'running',
            'modulus': data['modulus'], 'exhaustive': False, 'records': [], 'certificates': []}
  for index, pair in enumerate(data['records'][:args.maximum_pairs]):
    left, right = list(pair['input_basis']), pair['output_basis']
    if args.append_input_digit is not None:
      left.append(args.append_input_digit)
    certificate, diagnostic = search(data['modulus'], left, right, source=source,
        timeout=args.seconds_per_pair, iterations=args.iterations, threads=args.threads, seed=index,
        omit_zero_fiber=args.omit_zero_fiber,
        maximum_original_variables=args.maximum_original_variables, lazy_rows=args.lazy_rows,
        reweight_mode=args.reweight_mode)
    record = {'input_basis': left, 'output_basis': right, **diagnostic}
    report['records'].append(record)
    atomic_json(args.output, report)  # Retain the near point even if repair stops.
    if certificate is None and args.repair_seconds > 0 and diagnostic['best_point'] is not None:
      certificate, repair = repair_point(data['modulus'], left, right, diagnostic['best_point'],
          timeout=args.repair_seconds, threads=args.threads, release_groups=args.release_zero_groups,
          omit_zero_fiber=args.omit_zero_fiber)
      diagnostic['repair'] = repair
      record['repair'] = repair
    if certificate:
      report['certificates'].append(certificate)
      print(json.dumps({'event': 'verified_descent_square', 'modulus': data['modulus'],
                        'radix_variables': len(left) + len(right),
                        'variables': len(left) + len(right) + certificate.get('auxiliary_bits', 0),
                        'maxQ': certificate['max_abs_coefficient']}), flush=True)
    atomic_json(args.output, report)
  report['status'] = 'finished_sample'
  atomic_json(args.output, report)


if __name__ == '__main__':
  main()

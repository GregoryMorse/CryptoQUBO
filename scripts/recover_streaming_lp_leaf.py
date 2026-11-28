#!/usr/bin/env python3
"""Search small integer neighborhoods of a fully separated fixed-chart LP.

The LP supplies a direction; small boxes around scaled copies avoid the huge
integer coefficient domains of a direct min-max MILP.  This is a heuristic
recovery lane, not a lower-bound proof.  All accepted candidates undergo the
same exhaustive integer energy/semantic audit as the streaming polisher.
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

from sat_qubo.modular_cache import load_modular_cache
from scripts.polish_streaming_fixed_leaf import (
  atomic_json, features, score, separate, side_residues, thresholds,
)


def neighborhood_bounds(point, scale, radius, maximum):
  center = np.asarray(point, dtype=float) * scale
  return (np.maximum(-maximum, np.floor(center) - radius),
          np.minimum(maximum, np.ceil(center) + radius))


def main():
  import gurobipy as gp

  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument('source', type=Path)
  parser.add_argument('--scales', default='2,4,8,16,32,64')
  parser.add_argument('--radius', type=int, default=2)
  parser.add_argument('--seconds-per-scale', type=float, default=20)
  parser.add_argument('--threads', type=int, default=4)
  parser.add_argument('--maximum-coefficient', type=int)
  parser.add_argument('--output', type=Path, required=True)
  args = parser.parse_args()
  source = json.loads(args.source.read_text(encoding='utf-8'))
  modulus, target = int(source['modulus']), int(source['target'])
  lp = next(row for row in source['attempts'] if not row['integer'] and row['status'] == 'lp_feasible')
  point = np.asarray(lp['continuous_coefficients'], dtype=float)
  left_basis, right_basis = tuple(source['left_basis']), tuple(source['right_basis'])
  width = len(left_basis) + len(right_basis)
  if width > 22 or args.radius < 0 or args.seconds_per_scale <= 0:
    parser.error('invalid width/radius/time budget')
  left, right = side_residues(left_basis, modulus), side_residues(right_basis, modulus)
  # Reuse the exact same min-popcount semantic transversal as the LP lane.
  entry = load_modular_cache()[(modulus, target, False)]
  if tuple(entry[2]) != left_basis or tuple(entry[3]) != right_basis:
    raise ValueError('source and current cache have different radix coordinates')
  selected = {}
  for lw, rw, _ in entry[5]:
    semantic = int(left[lw]), int(right[rw])
    word = int(lw) | (int(rw) << len(left_basis))
    if semantic not in selected or (word.bit_count(), word) < (selected[semantic].bit_count(), selected[semantic]):
      selected[semantic] = word
  zero_words = source.get('selected_words', sorted(selected.values()))
  _, zero_features = features(zero_words, width)
  incumbent = tuple(map(int, source['coefficients']))
  maximum = min(score(incumbent)[0] - 1, args.maximum_coefficient or score(incumbent)[0] - 1)
  report = {'format': 'cryptoqubo.streaming-lp-neighborhood.v1',
            'status': 'unknown', 'modulus': modulus, 'target': target,
            'left_basis': left_basis, 'right_basis': right_basis,
            'auxiliary_bits': 0, 'source': str(args.source),
            'baseline_score': score(incumbent), 'attempts': []}
  started = time.monotonic()
  for scale in map(int, args.scales.split(',')):
    lb, ub = neighborhood_bounds(point, scale, args.radius, maximum)
    if np.any(lb > ub):
      continue
    model = gp.Model('small_integer_lp_neighborhood')
    model.Params.OutputFlag = 0
    model.Params.Threads = args.threads
    model.Params.SoftMemLimit = 3
    model.Params.MIPFocus = 1
    model.Params.SolutionLimit = 1
    q = model.addMVar(len(point), lb=lb, ub=ub, vtype=gp.GRB.INTEGER)
    model.addMConstr(zero_features.astype(float), q, gp.GRB.EQUAL, np.zeros(len(selected)))
    active = set()

    def add_rows(words):
      new = sorted(set(map(int, words)) - active)
      if not new:
        return
      active.update(new)
      _, matrix = features(new, width)
      rhs = thresholds(new, left, right, len(left_basis), modulus, target)
      model.addMConstr(matrix.astype(float), q, gp.GRB.GREATER_EQUAL, rhs.astype(float))

    add_rows(np.linspace(0, (1 << width) - 1, min(4096, 1 << width), dtype=np.uint64))
    # Rank the relaxed deficits to seed the integer model with critical rows.
    bad, _ = separate(np.rint(point * scale), left, right, modulus, target)
    add_rows(bad)
    deadline = time.monotonic() + args.seconds_per_scale
    attempt = {'scale': scale, 'radius': args.radius, 'status': 'unknown'}
    try:
      while time.monotonic() < deadline:
        model.Params.TimeLimit = max(.01, deadline - time.monotonic())
        model.optimize()
        attempt.update(solver_status=int(model.Status), active_rows=len(active))
        if model.Status == gp.GRB.INFEASIBLE:
          attempt['status'] = 'box_infeasible'
          break
        if not model.SolCount:
          break
        candidate = tuple(map(lambda value: int(round(value)), q.X))
        bad, audit = separate(candidate, left, right, modulus, target, exact=True)
        if audit['status'] == 'verified':
          report.update(status='sat', coefficients=candidate, score=score(candidate),
                        max_abs_coefficient=score(candidate)[0],
                        nonzero_coefficients=score(candidate)[1],
                        coefficient_l1=score(candidate)[2], verification=audit)
          attempt['status'] = 'verified'
          print(json.dumps({'event': 'verified_neighborhood_leaf', 'modulus': modulus,
                            'score': score(candidate), 'scale': scale}), flush=True)
          break
        add_rows(bad)
    finally:
      model.dispose()
      report['attempts'].append(attempt)
      report['seconds'] = time.monotonic() - started
      atomic_json(args.output, report)
    if report['status'] == 'sat':
      break


if __name__ == '__main__':
  main()

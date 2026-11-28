#!/usr/bin/env python3
"""Finite feasibility-first probe of actual catalog-parent radix extensions.

This is a ranked sample, not an exhaustive/minimum-width proof.  The grammar
preserves explicit parent provenance and tests mixed operands.  Max-Q=2
is not a discovery constraint.  The native model uses a generous explicit
coefficient cap; negative outcomes are scoped to that cap, not unrestricted
radix infeasibility.  Coordinate/unit-scaling orbits are deduplicated first.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import json
import math
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from sat_qubo.modular_qubo import ExistentialModularMultiplicationProblem, synthesize_existential_modular_multiplication_qubo
from scripts.construct_leaf_gap_tree import atomic_json, subset_residues
from scripts.construct_minimum_modular_feasibility_tree import pair_orbit_key


def candidates(entries, modulus, maximum_width, per_width=4):
  operands = defaultdict(list)
  for (parent, target, square), entry in entries.items():
    if square or target != 1 or parent >= modulus or entry[7]:
      continue
    for side in (2, 3):
      basis = tuple(sorted(map(int, entry[side])))
      if len(basis) + 1 > maximum_width - math.ceil(math.log2(modulus)):
        continue
      for digit in {modulus - parent, modulus - 1 - sum(basis), modulus - sum(basis)}:
        if digit <= 0:
          continue
        extended = tuple(sorted((*basis, digit)))
        if subset_residues(extended, modulus) != set(range(modulus)):
          continue
        origin = {'parent_modulus': parent, 'parent_basis': basis, 'digit': digit}
        if origin not in operands[extended]:
          operands[extended].append(origin)
  by_width = defaultdict(list)
  keys = sorted(operands, key=lambda basis: (len(basis), basis))
  existing = entries.get((modulus, 1, False))
  seen = {pair_orbit_key(modulus, existing[2], existing[3])} if existing else set()
  for index, left in enumerate(keys):
    for right in keys[index:]:
      width = len(left) + len(right)
      if width > maximum_width:
        continue
      orbit = pair_orbit_key(modulus, left, right)
      if orbit in seen:
        continue
      seen.add(orbit)
      by_width[width].append((left, right, operands[left], operands[right]))
  result = []
  for width, rows in sorted(by_width.items()):
    # Prefer diversity over repeated unit digits, but keep both symmetric and
    # asymmetric pairs in each finite width sample.
    rows.sort(key=lambda row: (sum(x == 1 for x in row[0] + row[1]),
                              -len(set(row[0])) - len(set(row[1])),
                              abs(sum(row[0]) - sum(row[1])), row[:2]))
    symmetric = [row for row in rows if row[0] == row[1]]
    mixed = [row for row in rows if row[0] != row[1]]
    selected = symmetric[:max(1, per_width // 2)] + mixed[:max(1, per_width // 2)]
    for row in rows:
      if len(selected) >= per_width:
        break
      if row not in selected:
        selected.append(row)
    result.extend(selected[:per_width])
  return result


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument('modulus', type=int)
  parser.add_argument('--maximum-width', type=int, default=16)
  parser.add_argument('--per-width', type=int, default=4)
  parser.add_argument('--lp-seconds', type=float, default=1)
  parser.add_argument('--ilp-seconds', type=float, default=4)
  parser.add_argument('--max-seconds', type=float, default=180)
  parser.add_argument('--threads', type=int, default=4)
  parser.add_argument('--discovery-coefficient-cap', type=int, default=4096)
  parser.add_argument('--cache', type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument('--output', type=Path, required=True)
  args = parser.parse_args()
  if not 2 <= args.modulus or not 2 <= args.maximum_width <= 16:
    parser.error('the dense one-shot lane is limited to 16 variables')
  if args.per_width < 1 or args.discovery_coefficient_cap < 1 or min(args.lp_seconds, args.ilp_seconds, args.max_seconds) <= 0:
    parser.error('positive sample counts and budgets are required')
  entries = load_modular_cache(args.cache)
  pairs = candidates(entries, args.modulus, args.maximum_width, args.per_width)
  report = {'format': 'cryptoqubo.compact-parent-probe.v1', 'modulus': args.modulus,
            'status': 'running', 'exhaustive': False, 'candidate_count': len(pairs),
            'discovery_coefficient_cap': args.discovery_coefficient_cap,
            'records': [], 'certificates': []}
  started = time.monotonic()
  for left, right, left_origins, right_origins in pairs:
    if time.monotonic() - started >= args.max_seconds:
      break
    problem = ExistentialModularMultiplicationProblem(args.modulus, 1, left, right)
    result = synthesize_existential_modular_multiplication_qubo(
      problem, 0, coefficient_bound=args.discovery_coefficient_cap,
      timeout=args.ilp_seconds, threads=args.threads, soft_memory_limit_gb=3,
      selector_formulation='big-m',
      lp_prefilter=True, relaxation_timeout=args.lp_seconds)
    certificate = None
    lp_status = 'native_prefilter_requested'
    solve = {'status': result.status, 'message': result.message}
    if result.status == 'sat':
      # The native solver already performs an exhaustive integer audit.
      certificate = {'status': 'sat', 'modulus': args.modulus, 'target': 1,
                     'left_basis': left, 'right_basis': right, 'auxiliary_bits': 0,
                     'coefficients': result.coefficients,
                     'zero_witnesses': result.zero_witnesses,
                     'max_abs_coefficient': max(map(abs, result.coefficients)),
                     'method': 'native-coefficient-model-parent-extension'}
    row = {'left_basis': left, 'right_basis': right, 'left_origins': left_origins,
           'right_origins': right_origins, 'lp_status': lp_status,
           'solver': solve, 'status': 'sat' if certificate else 'bounded_infeasible' if result.status in ('unsat', 'infeasible') else 'unknown'}
    report['records'].append(row)
    if certificate:
      report['certificates'].append(certificate)
      print(json.dumps({'event': 'verified_parent_leaf', 'modulus': args.modulus,
                        'variables': len(left) + len(right),
                        'maxQ': certificate['max_abs_coefficient']}), flush=True)
    report['seconds'] = time.monotonic() - started
    atomic_json(args.output, report)
  report['status'] = 'finished_sample' if len(report['records']) == len(pairs) else 'wall_limit'
  atomic_json(args.output, report)


if __name__ == '__main__':
  main()

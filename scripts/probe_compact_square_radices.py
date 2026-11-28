#!/usr/bin/env python3
"""Feasibility-first square probe with compressed outputs and expanded inputs.

Samples real catalog/complete-sequence input parents and exact output-cover
radices.  Cheap fixed-chart LPs precede the native selector MILP.  Every SAT
certificate is checked over the full Boolean cube with integer arithmetic.
Neither a chart rejection nor a finite sample proves radix-family UNSAT.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import json
import math
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.factoring_qubo import find_valid_bases
from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.modular_qubo import ExistentialModularSquareProblem, synthesize_existential_modular_multiplication_qubo
from scripts.construct_leaf_gap_tree import balanced_gap_basis, subset_residues
from scripts.polish_streaming_fixed_leaf import atomic_json, features, separate, side_residues, thresholds
from scripts.probe_fixed_chart_basis_pairs import chart_scores, selected_rows
from scripts.scan_modular_square_bases import canonical_square_radix_pair, residue_counts, square_domain_score
from scripts.search_parent_grammar_feasibility_first import continuous_fixed_chart


def input_pool(modulus, extras=2):
  minimum = (modulus - 1).bit_length()
  bases = {balanced_gap_basis(modulus), tuple(1 << bit for bit in range(minimum))}
  entries = load_modular_cache()
  for (n, k, square), entry in entries.items():
    if n == modulus:
      bases.add(tuple(entry[2]))
      if not square:
        bases.add(tuple(entry[3]))
    elif n < modulus and square:
      gap = modulus - n
      candidate = tuple(entry[2]) + (gap,)
      if len(candidate) <= minimum + extras and subset_residues(candidate, modulus) == set(range(modulus)):
        bases.add(candidate)
  result = {}
  for basis in bases:
    basis = tuple(sorted(basis))
    if len(basis) <= minimum + extras:
      result[basis] = {'source': 'catalog-or-complete-sequence', 'basis': basis}
  for width in range(minimum, minimum + extras):
    for basis in tuple(result):
      if len(basis) != width:
        continue
      for digit in (1, 2, 4):
        child = tuple(sorted((*basis, digit)))
        result.setdefault(child, {'source': 'repeated-low-digit', 'parent_basis': basis, 'digit': digit})
  return result


def output_pool(modulus, maximum=8):
  qr = {value * value % modulus for value in range(modulus)}
  information_width = math.ceil(math.log2(len(qr)))
  for width in range(information_width, information_width + 2):
    rows = []
    enumerated = 0
    for basis in find_valid_bases(modulus, width, qr, nowrap=False):
      if not all(basis):
        continue
      enumerated += 1
      counts = residue_counts(modulus, basis)
      quality = (min(counts[value] for value in qr),
                 sum(counts[value] for value in qr), -max(counts), -sum(basis))
      rows.append((quality, tuple(basis)))
    if rows:
      rows.sort(reverse=True)
      return tuple(basis for _quality, basis in rows[:maximum]), {'information_width': information_width, 'output_width': width, 'enumerated': enumerated}
  raise ValueError('no output cover at either requested width')


def pair_sample(modulus, inputs, outputs, per_width=2):
  by_width = defaultdict(list)
  seen = set()
  for left, provenance in inputs.items():
    for right in outputs:
      orbit = canonical_square_radix_pair(modulus, left, right)
      if orbit in seen:
        continue
      seen.add(orbit)
      quality = square_domain_score(modulus, residue_counts(modulus, left), residue_counts(modulus, right))
      by_width[len(left) + len(right)].append((quality, left, right, provenance))
  result = []
  for width, rows in sorted(by_width.items()):
    rows.sort(reverse=True, key=lambda row: (row[0], -sum(x == 1 for x in row[1]), row[1:3]))
    result.extend(rows[:per_width])
  return result


def square_table(modulus, left_basis, right_basis):
  width = len(left_basis) + len(right_basis)
  words = np.arange(1 << width, dtype=np.uint64)
  bits, matrix = features(words, width)
  left = side_residues(left_basis, modulus)
  right = side_residues(right_basis, modulus)
  margins = thresholds(words, left, right, len(left_basis), modulus, -1, 'square')
  groups = [[] for _ in range(modulus)]
  for word in np.flatnonzero(margins == 0):
    value = int(left[int(word) & ((1 << len(left_basis)) - 1)])
    groups[value].append(int(word))
  return bits, matrix, margins, tuple(np.asarray(group, dtype=int) for group in groups)


def exact_certificate(modulus, left_basis, right_basis, coefficients, method):
  if max(map(abs, coefficients), default=0) > 10**9:
    return None  # Not a practical certificate; also keeps int64 audit safe.
  left, right = side_residues(left_basis, modulus), side_residues(right_basis, modulus)
  bad, audit = separate(coefficients, left, right, modulus, -1, exact=True, mode='square')
  if bad or audit['status'] != 'verified':
    return None
  return {'status': 'sat', 'mode': 'square', 'modulus': modulus, 'target': -1,
          'left_basis': left_basis, 'right_basis': right_basis, 'auxiliary_bits': 0,
          'coefficients': coefficients, 'max_abs_coefficient': max(map(abs, coefficients)),
          'nonzero_coefficients': sum(value != 0 for value in coefficients),
          'coefficient_l1': sum(map(abs, coefficients)),
          'verification': audit, 'method': method}


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument('modulus', type=int)
  parser.add_argument('--extra-inputs', type=int, default=2)
  parser.add_argument('--per-width', type=int, default=2)
  parser.add_argument('--output-bases', type=int, default=8)
  parser.add_argument('--charts', type=int, default=4)
  parser.add_argument('--lp-seconds', type=float, default=1)
  parser.add_argument('--milp-seconds', type=float, default=8)
  parser.add_argument('--coefficient-cap', type=int, default=4096)
  parser.add_argument('--max-seconds', type=float, default=240)
  parser.add_argument('--threads', type=int, default=4)
  parser.add_argument('--output', type=Path, required=True)
  args = parser.parse_args()
  if not 2 <= args.modulus <= 41 or not 0 <= args.extra_inputs <= 3:
    parser.error('this finite probe covers moduli 2..41 with at most 3 expanded inputs')
  if min(args.per_width, args.output_bases, args.charts, args.threads, args.coefficient_cap) < 1:
    parser.error('counts, threads and coefficient cap must be positive')
  started = time.monotonic()
  inputs = input_pool(args.modulus, args.extra_inputs)
  outputs, output_audit = output_pool(args.modulus, args.output_bases)
  pairs = pair_sample(args.modulus, inputs, outputs, args.per_width)
  report = {'format': 'cryptoqubo.compact-square-probe.v1', 'status': 'running',
            'modulus': args.modulus, 'exhaustive': False, 'output_cover_audit': output_audit,
            'candidate_count': len(pairs), 'records': [], 'certificates': []}
  atomic_json(args.output, report)
  for index, (_quality, left, right, origin) in enumerate(pairs):
    if time.monotonic() - started >= args.max_seconds:
      break
    bits, matrix, margins, groups = square_table(args.modulus, left, right)
    attempts = []
    certificate = None
    for chart_index, (name, scores) in enumerate(chart_scores(bits, index)):
      if chart_index >= args.charts:
        break
      selected = selected_rows(groups, scores)
      coefficients, lp = continuous_fixed_chart(matrix, margins, selected, bound=0,
        timeout=args.lp_seconds, threads=args.threads, seed=index)
      attempts.append({'chart': name, **lp})
      if coefficients is not None:
        certificate = exact_certificate(args.modulus, left, right, coefficients, 'fixed-chart-unrestricted-square-LP')
        if certificate is not None:
          break
    if certificate is None:
      problem = ExistentialModularSquareProblem(args.modulus, left, right)
      result = synthesize_existential_modular_multiplication_qubo(
        problem, 0, coefficient_bound=args.coefficient_cap,
        timeout=args.milp_seconds, threads=args.threads, soft_memory_limit_gb=3,
        selector_formulation='big-m', lp_prefilter=True, relaxation_timeout=args.lp_seconds)
      attempts.append({'phase': 'native_selector_feasibility', 'status': result.status,
                       'coefficient_cap': args.coefficient_cap})
      if result.status == 'sat':
        certificate = exact_certificate(args.modulus, left, right, result.coefficients, 'native-square-parent-feasibility')
    report['records'].append({'input_basis': left, 'output_basis': right,
                             'input_origin': origin, 'attempts': attempts,
                             'status': 'sat' if certificate else 'unknown'})
    if certificate is not None:
      report['certificates'].append(certificate)
      print(json.dumps({'event': 'verified_square', 'modulus': args.modulus,
                        'variables': len(left) + len(right),
                        'maxQ': certificate['max_abs_coefficient']}), flush=True)
    report['seconds'] = time.monotonic() - started
    atomic_json(args.output, report)
  report['status'] = 'finished_sample' if len(report['records']) == len(pairs) else 'wall_limit'
  atomic_json(args.output, report)


if __name__ == '__main__':
  main()

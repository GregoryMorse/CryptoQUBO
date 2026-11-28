#!/usr/bin/env python3
"""Transfer verified square charts before searching free semantic selectors.

This is a finite, explicitly heuristic probe, not an exhaustive radix search.
Inputs extend the newly verified modulo-13 chart by one coordinate. Outputs
extend its three-coordinate decoder by two coordinates, keeping only exact
quadratic-residue covers. Seed energies choose representatives; unrestricted
fixed-chart LPs test them before any integer coefficient polishing.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.construct_leaf_gap_tree import subset_residues
from scripts.polish_streaming_fixed_leaf import atomic_json, features
from scripts.probe_compact_square_radices import exact_certificate, square_table
from scripts.probe_fixed_chart_basis_pairs import selected_rows
from scripts.search_parent_grammar_feasibility_first import continuous_fixed_chart


def decoder_extensions(modulus, source):
  """Keep coordinate ancestry and verify both residue interfaces exactly."""
  if modulus <= int(source['modulus']):
    raise ValueError('extension modulus must exceed its source')
  left = tuple(map(int, source['left_basis']))
  right = tuple(map(int, source['right_basis']))
  qr = {x * x % modulus for x in range(modulus)}
  inputs = [left + (digit,) for digit in range(1, modulus)
            if subset_residues(left + (digit,), modulus) == set(range(modulus))]
  outputs = [right + (first, second)
             for first, second in itertools.combinations_with_replacement(range(1, modulus), 2)
             if qr <= subset_residues(right + (first, second), modulus)]
  # Keep unchanged parent ports; repeated-coordinate permutations are harmless
  # but different extension positions are not claimed to be equivalent.
  inputs.sort(key=lambda basis: (abs(basis[-1] - (modulus - source['modulus'])), basis))
  outputs.sort(key=lambda basis: (sum(basis), basis))
  return inputs, outputs


def seed_scores(bits, source, left_width, perturbations=8):
  """Evaluate the old verified cell on inherited ports of the bigger cube."""
  old_left = len(source['left_basis'])
  old_right = len(source['right_basis'])
  inherited = tuple(range(old_left)) + tuple(range(left_width, left_width + old_right))
  projected = bits[:, inherited]
  words = projected.astype(np.uint64) @ (np.uint64(1) << np.arange(len(inherited), dtype=np.uint64))
  _, matrix = features(words, len(inherited))
  base = matrix @ np.asarray(source['coefficients'], dtype=np.int64)
  extras = [index for index in range(bits.shape[1]) if index not in inherited]
  yield 'inherited_cell', base
  yield 'inherited_cell_min_extra', 16 * base + bits[:, extras].sum(axis=1)
  yield 'inherited_cell_max_extra', 16 * base - bits[:, extras].sum(axis=1)
  for index in range(perturbations):
    rng = np.random.default_rng(20261001 + index)
    scores = (8 * base).astype(np.int64)
    scores += bits @ rng.integers(-8, 9, size=bits.shape[1])
    # Perturb only the interface to new ports, not every old coefficient.
    for extra in extras:
      scores += (bits[:, extra, None] * bits) @ rng.integers(-4, 5, size=bits.shape[1])
    yield f'inherited_interface_{index}', scores


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument('modulus', type=int)
  parser.add_argument('--seed-certificate', type=Path, required=True)
  parser.add_argument('--charts', type=int, default=11)
  parser.add_argument('--lp-seconds', type=float, default=1)
  parser.add_argument('--max-seconds', type=float, default=450)
  parser.add_argument('--maximum-pairs', type=int, default=80)
  parser.add_argument('--threads', type=int, default=4)
  parser.add_argument('--output', type=Path, required=True)
  args = parser.parse_args()
  if not 17 <= args.modulus <= 41 or min(args.charts, args.maximum_pairs, args.threads) < 1:
    parser.error('finite probe supports moduli 17..41 and positive budgets')
  source = json.loads(args.seed_certificate.read_text())
  if source.get('mode') != 'square' or source.get('status') != 'sat' or source.get('auxiliary_bits', 0):
    parser.error('source must be a SAT aux=0 square certificate')
  # The source is evidence only after independent integer verification.
  if exact_certificate(source['modulus'], source['left_basis'], source['right_basis'],
                       source['coefficients'], 'seed-audit') is None:
    raise ValueError('seed certificate failed exact verification')
  inputs, outputs = decoder_extensions(args.modulus, source)
  pairs = list(itertools.product(inputs, outputs))[:args.maximum_pairs]
  report = {'format': 'cryptoqubo.compact-square-probe.v1', 'status': 'running',
            'modulus': args.modulus, 'exhaustive': False, 'seed': str(args.seed_certificate),
            'input_count': len(inputs), 'output_count': len(outputs),
            'total_extension_pairs': len(inputs) * len(outputs),
            'candidate_count': len(pairs), 'records': [], 'certificates': []}
  started = time.monotonic()
  atomic_json(args.output, report)
  for left, right in pairs:
    if time.monotonic() - started >= args.max_seconds:
      break
    bits, matrix, margins, groups = square_table(args.modulus, left, right)
    seen_charts = set()
    attempts = []
    certificate = None
    for chart_index, (name, scores) in enumerate(seed_scores(bits, source, len(left), args.charts)):
      if chart_index >= args.charts or time.monotonic() - started >= args.max_seconds:
        break
      selected = selected_rows(groups, scores)
      if selected in seen_charts:
        continue
      seen_charts.add(selected)
      coefficients, lp = continuous_fixed_chart(matrix, margins, selected, bound=0,
          timeout=args.lp_seconds, threads=args.threads, seed=chart_index)
      attempts.append({'chart': name, **lp})
      if coefficients is not None:
        certificate = exact_certificate(args.modulus, left, right, coefficients,
                                         'inherited-square-chart-LP')
        if certificate is not None:
          break
    report['records'].append({'input_basis': left, 'output_basis': right,
                              'attempts': attempts, 'status': 'sat' if certificate else 'unknown'})
    if certificate:
      report['certificates'].append(certificate)
      print(json.dumps({'event': 'verified_seeded_square', 'modulus': args.modulus,
                        'variables': len(left) + len(right),
                        'maxQ': certificate['max_abs_coefficient']}), flush=True)
    report['seconds'] = time.monotonic() - started
    atomic_json(args.output, report)
  report['status'] = 'finished_sample' if len(report['records']) == len(pairs) else 'wall_limit'
  atomic_json(args.output, report)


if __name__ == '__main__':
  main()

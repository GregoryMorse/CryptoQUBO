#!/usr/bin/env python3
"""Complete a nearly exposed square relation with <=2 isolation witnesses.

If Q is nonnegative and separates every invalid word, but misses a valid word
v of energy c>0, add c*a*(d_H(x,v)-1). Only at v is that affine correction
negative; there it cancels c. Everywhere else it is nonnegative. For distinct
target words at most one correction is negative at a time. This produces an
exact quadratic completion, not a zero-auxiliary/radix-absorption claim.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.polish_cached_modular_leaf import lifted_qubo_features, lifted_relation_rows
from scripts.polish_streaming_fixed_leaf import atomic_json, common_denominator_candidates
from scripts.probe_compact_square_radices import square_table


def isolate_missing_words(base, width, targets):
  """Return the original/auxiliary cache ordering, with no aux-aux terms."""
  if len(set(word for word, _energy in targets)) != len(targets):
    raise ValueError('isolation words must be distinct')
  if len(base) != width * (width + 1) // 2 + 1:
    raise ValueError('base coefficient count does not match width')
  cross, auxiliary = [], []
  for word, energy in targets:
    if not 0 <= word < 1 << width or energy <= 0:
      raise ValueError('target must be a Boolean word of positive base energy')
    cross.extend(energy * (-1 if (word >> bit) & 1 else 1) for bit in range(width))
    auxiliary.append(energy * (word.bit_count() - 1))
  return (*map(int, base[:-1]), *cross, *auxiliary,
          *(0 for first in range(len(targets)) for second in range(first+1, len(targets))),
          int(base[-1]))


def recover_partial_square_separator(modulus, left, right, point):
  """Recover only a globally separated integer point, without claiming SAT."""
  width = len(left) + len(right)
  if width > 15:
    raise ValueError('completion lane is limited to fifteen original variables')
  _bits, matrix, margins, groups = square_table(modulus, left, right)
  if any(not len(group) for group in groups):
    raise ValueError('radices omit part of the square relation')
  zero_rows = [word for word, minimum in zip(point['selected_words'], point['fiber_minima'])
               if abs(minimum) <= 1e-7]
  base = None
  for candidate in common_denominator_candidates(point['continuous_coefficients'],
      matrix[zero_rows], denominator_limit=256, maximum=10000):
    energies = matrix.astype(np.int64) @ np.asarray(candidate, dtype=np.int64)
    if np.all(energies >= margins):
      base = candidate
      break
  if base is None:
    raise ValueError('no small exact integer partial separator was recovered')
  return _bits,matrix,margins,groups,base,energies


def complete_square_point(modulus, left, right, point, maximum_auxiliaries=1):
  """Recover and verify a full integer certificate, never a partial SAT."""
  if not 0 <= maximum_auxiliaries <= 2:
    raise ValueError('at most two completion witnesses are supported')
  width = len(left) + len(right)
  _bits,matrix,margins,groups,base,energies = recover_partial_square_separator(
      modulus,left,right,point)
  missing = [index for index, group in enumerate(groups) if np.min(energies[group]) > 0]
  if len(missing) > maximum_auxiliaries:
    raise ValueError(f'completion would require {len(missing)} isolation witnesses')
  targets = []
  for index in missing:
    word = int(groups[index][np.argmin(energies[groups[index]])])
    targets.append((word, int(energies[word])))
  coefficients = isolate_missing_words(base, width, targets)
  total = width + len(targets)
  if total > 16:
    raise ValueError('the exhaustive lifted completion is limited to sixteen total variables')
  words = np.arange(1 << total, dtype=np.uint64)
  bits = ((words[:, None] >> np.arange(total, dtype=np.uint64)) & 1).astype(np.int8)
  lifted = lifted_qubo_features(bits, width).astype(np.int64)
  lifted_energies = lifted @ np.asarray(coefficients, dtype=np.int64)
  valid_rows, lifted_groups = lifted_relation_rows(modulus, 0, tuple(left), tuple(right), bits, 'square')
  valid = np.zeros(len(words), dtype=bool)
  valid[valid_rows] = True
  if (np.any(lifted_energies < 0) or np.any(lifted_energies[~valid] < 1)
      or any(np.min(lifted_energies[group]) != 0 for group in lifted_groups)):
    raise AssertionError('completion failed exhaustive integer verification')
  certificate = {'status': 'sat', 'mode': 'square', 'modulus': modulus, 'target': -1,
                 'left_basis': left, 'right_basis': right, 'auxiliary_bits': len(targets),
                 'coefficients': coefficients, 'max_abs_coefficient': max(map(abs, coefficients)),
                 'nonzero_coefficients': sum(c != 0 for c in coefficients),
                 'coefficient_l1': sum(map(abs, coefficients)),
                 'construction': 'partial separator plus affine Hamming isolation witnesses',
                 'missing_input_residues_before_completion': missing,
                 'isolation_words_and_energies': targets,
                 'verification': {'status': 'verified', 'assignments': 1 << total,
                                  'covered_semantics': len(lifted_groups),
                                  'zero_states': int(np.count_nonzero(lifted_energies == 0)),
                                  'minimum_invalid_energy': int(lifted_energies[~valid].min())}}
  return certificate


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument('point', type=Path)
  parser.add_argument('--maximum-auxiliaries', type=int, default=1, choices=(1,2))
  parser.add_argument('--output', type=Path, required=True)
  args = parser.parse_args()
  data = json.loads(args.point.read_text())
  candidates = [row for row in data['records'] if row.get('best_point')]
  if not candidates:
    raise ValueError('no fully checked continuous point to complete')
  record = min(candidates, key=lambda row: (
      -row['best_point']['approximately_zero_fibers'],
      row['best_point'].get('sum_required_fiber_minima',row['best_sum_fiber_minima'])))
  certificate = complete_square_point(data['modulus'], record['input_basis'],
      record['output_basis'], record['best_point'], args.maximum_auxiliaries)
  atomic_json(args.output, certificate)
  print(json.dumps({key: certificate[key] for key in ('modulus', 'auxiliary_bits',
      'max_abs_coefficient', 'missing_input_residues_before_completion', 'verification')}))


if __name__ == '__main__':
  main()

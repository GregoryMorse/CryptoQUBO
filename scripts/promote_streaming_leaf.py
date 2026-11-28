#!/usr/bin/env python3
"""Independently reverify and promote compact aux=0 streaming certificates."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache, save_modular_cache
from sat_qubo.modular_qubo import ExistentialModularMultiplicationProblem, ExistentialModularSquareProblem
from scripts.generate_qubo_mod_cache import cache_entry, cache_entry_score, square_cache_entry
from scripts.polish_streaming_fixed_leaf import separate, side_residues


def verified_streaming_entry(record, *, allow_small_auxiliary=False, maximum_auxiliary_bits=2):
  if record.get('left_offset', 0) or record.get('right_offset', 0):
    raise ValueError('nonzero affine offsets require the affine catalog; never discard them')
  auxiliary_bits = int(record.get('auxiliary_bits', 0))
  if record['status'] != 'sat' or auxiliary_bits < 0 or (
      auxiliary_bits != 0 and not allow_small_auxiliary):
    raise ValueError('only SAT aux=0 certificates are supported')
  if maximum_auxiliary_bits not in (2,3) or auxiliary_bits > maximum_auxiliary_bits:
    raise ValueError('lifted audit exceeds its explicit small-auxiliary limit')
  mode = record.get('mode', 'product')
  if mode not in ('product', 'square'):
    raise ValueError('mode must be product or square')
  modulus, target = int(record['modulus']), int(record['target'])
  left_basis, right_basis = tuple(record['left_basis']), tuple(record['right_basis'])
  width = len(left_basis) + len(right_basis)
  if width > 22 or (auxiliary_bits and width + auxiliary_bits > 18):
    raise ValueError('this audit lane permits <=22 originals, or <=18 total with small auxiliaries')
  if any(int(value) != value for value in record['coefficients']):
    raise ValueError('certificate coefficients must be exact integers')
  coefficients = tuple(map(int, record['coefficients']))
  total = width + auxiliary_bits
  if len(coefficients) != total * (total + 1) // 2 + 1 or max(map(abs, coefficients)) > 10**9:
    raise ValueError('invalid coefficient count or unsafe integer evaluation bound')
  left, right = side_residues(left_basis, modulus), side_residues(right_basis, modulus)
  expected_output = {x * x % modulus for x in range(modulus)} if mode == 'square' else set(range(modulus))
  if set(map(int, left)) != set(range(modulus)) or not expected_output <= set(map(int, right)):
    raise ValueError('radices must cover the full semantic residue interface')
  problem = (ExistentialModularSquareProblem(modulus, left_basis, right_basis)
             if mode == 'square' else
             ExistentialModularMultiplicationProblem(modulus, target, left_basis, right_basis))
  witnesses = []
  if auxiliary_bits:
    import numpy as np
    from scripts.polish_cached_modular_leaf import lifted_qubo_features, lifted_relation_rows
    words = np.arange(1 << total, dtype=np.uint64)
    bits = ((words[:, None] >> np.arange(total, dtype=np.uint64)) & 1).astype(np.int8)
    matrix = lifted_qubo_features(bits, width).astype(np.int8)
    energy = matrix @ np.asarray(coefficients, dtype=np.int64)
    valid_rows, groups = lifted_relation_rows(modulus, target, left_basis, right_basis, bits, mode)
    valid = np.zeros(len(words), dtype=bool)
    valid[valid_rows] = True
    if (np.any(energy < 0) or np.any(energy[~valid] < 1)
        or any(np.min(energy[group]) != 0 for group in groups)):
      raise ValueError('certificate failed exhaustive integer lifted audit')
    for word in np.flatnonzero(energy == 0):
      original = tuple(map(int, bits[int(word), :width]))
      auxiliary = tuple(map(int, bits[int(word), width:]))
      witnesses.append((problem.residues(original), original, auxiliary))
    audit = {'status': 'verified', 'covered_semantics': len(groups),
             'zero_states': len(witnesses), 'assignments': 1 << total,
             'minimum_invalid_energy': int(energy[~valid].min())}
    key = (modulus, -1, True) if mode == 'square' else (modulus, target, False)
    entry = (square_cache_entry(problem, coefficients, witnesses) if mode == 'square'
             else cache_entry(problem, coefficients, witnesses))
    return key, entry, audit
  bad, audit = separate(coefficients, left, right, modulus, target, exact=True, mode=mode)
  if bad or audit['status'] != 'verified':
    raise ValueError(f'certificate failed exhaustive integer audit: {audit["status"]}')
  # The legacy cache contract lists every raw zero, not just one per semantic.
  for word in audit['all_zero_words']:
    bits = tuple((word >> bit) & 1 for bit in range(width))
    witnesses.append((problem.residues(bits), bits, ()))
  if mode == 'square':
    return (modulus, -1, True), square_cache_entry(problem, coefficients, witnesses), audit
  return (modulus, target, False), cache_entry(problem, coefficients, witnesses), audit


def certificate_records(payload):
  """Accept explicit research envelopes without weakening the per-leaf audit."""
  if payload.get('format') == 'cryptoqubo.integer-radix-rechart-census.v1':
    records = [row for row in payload.get('retained_candidates', ()) if row.get('status') == 'sat']
    if not records:
      raise ValueError('research census contains no SAT certificate')
    # This only unwraps records: the caller still independently checks offsets,
    # complete residue interfaces, ALL cube energies and semantic coverage.
    return records
  if payload.get('format') in ('cryptoqubo.chart-exchange-probe.v1',
                               'cryptoqubo.compact-square-probe.v1'):
    records = [row for row in payload.get('certificates', ()) if row.get('status') == 'sat']
    if not records:
      raise ValueError('research envelope contains no SAT certificate')
    return records
  return [payload]


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument('certificates', type=Path, nargs='+')
  parser.add_argument('--cache', type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument('--allow-small-auxiliary', action='store_true',
                      help='explicitly allow compact certificates with at most two auxiliaries')
  parser.add_argument('--maximum-auxiliary-bits',type=int,choices=(2,3),default=2,
                      help='a third collective state requires an additional explicit opt-in')
  args = parser.parse_args()
  entries = load_modular_cache(args.cache)
  reports = []
  for path in args.certificates:
    for record in certificate_records(json.loads(path.read_text(encoding='utf-8'))):
      key, entry, audit = verified_streaming_entry(record,
          allow_small_auxiliary=args.allow_small_auxiliary,
          maximum_auxiliary_bits=args.maximum_auxiliary_bits)
      existing = entries.get(key)
      before = cache_entry_score(existing) if existing is not None else None
      after = cache_entry_score(entry)
      accepted = (before is None or after < before or
                  (after == before and tuple(existing[6]) == tuple(entry[6])
                   and tuple(existing[5]) != tuple(entry[5])))
      if accepted:
        entries[key] = entry
      reports.append({'source': str(path), 'modulus': key[0], 'accepted': accepted,
                      'before': before, 'after': after,
                      'covered_semantics': audit['covered_semantics'],
                      'minimum_invalid_energy': audit['minimum_invalid_energy']})
  # Refresh the derived TXT even when every certificate ties its incumbent:
  # the inventory format may have gained clearer variable-count accounting.
  save_modular_cache(args.cache, entries)
  print(json.dumps({'cache': str(args.cache), 'certificates': reports}, indent=2))


if __name__ == '__main__':
  main()

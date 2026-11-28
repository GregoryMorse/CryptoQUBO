#!/usr/bin/env python3
"""Audit an exact relabelled prime leaf and retain its affine interface.

The offset-free compatibility leaf uses two *radix* ports and the independent
nonnegative penalty 1-A*B. Never silently drop affine offsets. This promotes
a finite verified example, not a uniform modular-inverse construction.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.generate_qubo_mod_maxq2_cache import _atomic_write, prime_power
from scripts.polish_streaming_fixed_leaf import atomic_json, side_residues
from scripts.promote_streaming_leaf import verified_streaming_entry
from scripts.wrap_affine_unit_leaf import compile_wrapped_affine_leaf

DEFAULT_AFFINE_OUTPUT = ROOT / 'sat_qubo/data/qubo_mod_n_eq_k_affine_prime_maxQ2.json'


def audit_and_wrap(payload):
    source = dict(payload['certificate'])
    p = source['modulus']
    if (payload.get('status') != 'sat' or prime_power(p) != (p, 1)
            or source.get('target') != 1 or source.get('auxiliary_bits') != 0
            or max(map(abs, source['coefficients'])) > 2):
        raise ValueError('an exact SAT maxQ2 aux-free prime unit certificate is required')
    wrapped = compile_wrapped_affine_leaf(source, independent_source_oracle=True)
    # A third, independently structured oracle checks ALL four port branches,
    # including the invalid ones, not just the source and polynomial identity.
    _key, _entry, full_audit = verified_streaming_entry(wrapped)
    proof = wrapped['verification']
    if (proof['all_zero_words'] != full_audit['all_zero_words']
            or full_audit['covered_semantics'] != p-1
            or full_audit['minimum_invalid_energy'] != 1):
        raise AssertionError('independent entire-wrapper audit disagrees')
    if any(set(map(int, (side_residues(source[f'{side}_basis'], p)
                               + source[f'{side}_offset']) % p)) != set(range(p))
           for side in ('left', 'right')):
        raise ValueError('the affine source must cover every residue on both sides')
    source['verification'] = proof['source_cube_audit']
    source['verification']['full_residue_interfaces_verified'] = True
    source['nonzero_coefficients'] = sum(q != 0 for q in source['coefficients'])
    source['coefficient_l1'] = sum(map(abs, source['coefficients']))
    source['construction'] = 'exact centered finite-field decoder relabeling of a verified quadratic zero geometry'
    source['coefficient_solver_used'] = False
    source['uniform_linear_recurrence_proved'] = False
    source['optimality_status'] = 'best-verified-observed; not a minimum-width proof'
    wrapped['verification']['independent_full_wrapper_cube_verified'] = True
    wrapped['verification']['independent_full_wrapper_assignments'] = 1 << wrapped['existing_variables']
    return source, wrapped


def save_affine_prime_leaf(path, source):
    """Merge by width/coefficients while preserving unrelated affine records."""
    previous = json.loads(path.read_text(encoding='utf-8')) if path.exists() else {}
    entries = {row['modulus']: row for row in previous.get('entries', [])}
    def rank(row):
        return (len(row['left_basis'])+len(row['right_basis']),
                max(map(abs, row['coefficients'])),
                sorted(row['left_basis']) != sorted(row['right_basis']),
                sum(q != 0 for q in row['coefficients']), sum(map(abs, row['coefficients'])))
    if source['modulus'] not in entries or rank(source) < rank(entries[source['modulus']]):
        entries[source['modulus']] = source
    payload = dict(previous, format='cryptoqubo.affine-prime-unit-maxq2-cache.v1',
        semantics='x=Lo+L.bits, y=Ro+R.bits modulo n; every unit inverse pair has a zero-energy representative',
        scope=dict(moduli='registered primes only', target=1, auxiliary_bits=0,
                   maximum_absolute_coefficient_including_constant=2),
        coefficient_order='left linears, right linears, lexicographic quadratic pairs, constant LAST',
        optimality_warning='Observed finite certificates, not a complete radix census or a uniform recurrence',
        entries=[entries[p] for p in sorted(entries)])
    atomic_json(path, payload)
    lines = ['# Verified affine prime unit leaves, aux=0 and literal max|Q|<=2 (generated)',
             '# Offsets are part of the decoder; NEVER discard them.',
             '# Other dyadic affine leaves remain in qubo_mod_n_eq_k_affine_dyadic_maxQ2.json.']
    for row in payload['entries']:
        lines.append(f"n={row['modulus']} k=1 Lo={row['left_offset']} L={tuple(row['left_basis'])} "
                     f"Ro={row['right_offset']} R={tuple(row['right_basis'])} "
                     f"vars={len(row['left_basis'])+len(row['right_basis'])} aux=0 "
                     f"max|Q|={max(map(abs,row['coefficients']))} nnz={row['nonzero_coefficients']} "
                     f"L1={row['coefficient_l1']} status=best-verified-observed source={row['source']}")
    _atomic_write(path.with_suffix('.txt'), '\n'.join(lines)+'\n')
    return payload


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--affine-output', type=Path, default=DEFAULT_AFFINE_OUTPUT)
    parser.add_argument('--wrapper-output', type=Path, required=True)
    args = parser.parse_args()
    source, wrapped = audit_and_wrap(json.loads(args.source.read_text(encoding='utf-8')))
    source['source'] = args.source.as_posix()
    wrapped['source'] = args.source.as_posix()
    save_affine_prime_leaf(args.affine_output, source)
    atomic_json(args.wrapper_output, wrapped)
    print(json.dumps(dict(modulus=source['modulus'], affine_variables=source['existing_variables'],
        wrapper_variables=wrapped['existing_variables'], max_abs_coefficient=wrapped['max_abs_coefficient'],
        covered_unit_semantics=wrapped['verification']['covered_semantics'],
        source_assignments=source['verification']['assignments'],
        wrapper_assignments=wrapped['verification']['independent_full_wrapper_assignments'])))


if __name__ == '__main__':
    main()

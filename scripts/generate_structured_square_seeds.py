#!/usr/bin/env python3
"""Finite, coverage-audited square seeds from dyadic and real parent radices.

This is a structural experiment, not an exhaustive grammar or a separator
theorem. Unit scaling and coordinate permutation preserve an existing square
certificate exactly. Its high-weight repeated coordinates suggest a small
candidate family, including patterns omitted by earlier low-digit probes.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.construct_leaf_gap_tree import subset_residues
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_compact_square_radices import exact_certificate, output_pool
from scripts.search_maxq2_template_radix_labels import permute_coefficients


def unit_scaled_square_seed(source, unit=2):
    p = int(source['modulus'])
    if source.get('auxiliary_bits', 0) or exact_certificate(p, source['left_basis'],
            source['right_basis'], source['coefficients'], 'source-audit') is None:
        raise ValueError('a verified zero-auxiliary square source is required')
    if math.gcd(unit, p) != 1:
        raise ValueError('square gauge must be an invertible unit')
    left = tuple(unit * weight % p for weight in source['left_basis'])
    right = tuple(unit * unit * weight % p for weight in source['right_basis'])
    left_order = sorted(range(len(left)), key=lambda i: (left[i], i))
    right_order = sorted(range(len(right)), key=lambda i: (right[i], i))
    permutation = (*left_order, *(len(left) + i for i in right_order))
    coefficients = permute_coefficients(source['coefficients'], permutation)
    seed = exact_certificate(p, tuple(left[i] for i in left_order),
                            tuple(right[i] for i in right_order), coefficients,
                            'verified unit-square gauge plus coordinate permutation')
    if seed is None:
        raise AssertionError('square gauge failed independent integer verification')
    seed['gauge_unit'] = unit
    seed['source_bases'] = [source['left_basis'], source['right_basis']]
    return seed


def structured_inputs(p, seed, extras=2):
    """A small candidate family; every returned input covers all residues."""
    k = (p - 1).bit_length()
    result = {}

    def add(basis, origin):
        basis = tuple(basis)
        if (k <= len(basis) <= k + extras and all(0 < w < p for w in basis)
                and subset_residues(basis, p) == set(range(p))):
            key = tuple(sorted(basis))
            result.setdefault(key, {'basis': basis, 'origin': origin})

    binary = tuple(1 << bit for bit in range(k))
    endpoint = (*binary[:-1], p - (1 << (k-1)))
    add(binary, 'binary')
    add(endpoint, 'complete-endpoint')
    parent = tuple(seed['left_basis'])
    gap = p - seed['modulus']
    if gap > 0:
        add((*parent, gap), 'verified-parent-plus-gap')
        # Keep the parent ports in front for the seeded objective.
        for digit in sorted(set(parent[-2:])):
            add((*parent, digit, gap), 'verified-parent-high-repeat-plus-gap')
    for base in (binary, endpoint):
        high = tuple(sorted(set(base[-2:])))
        for extra in range(1, extras + 1):
            for repeat in itertools.combinations_with_replacement(high, extra):
                add((*base, *repeat), 'repeated-high-dyadic')
    return result


def structured_pairs(p, seed, per_family_width=1):
    inputs = structured_inputs(p, seed)
    outputs, audit = output_pool(p, maximum=4)
    # The verified parent's three output ports are cheap to retain. Enumerate
    # only their two-digit extensions; do not search arbitrary input radices.
    prefix = tuple(seed['right_basis'])
    qr = {x*x % p for x in range(p)}
    inherited = [(*prefix, a, b)
                 for a, b in itertools.combinations_with_replacement(range(1, p), 2)
                 if qr <= subset_residues((*prefix, a, b), p)]
    inherited.sort(key=lambda basis: (sum(basis), basis))
    selected_outputs = inherited[:2] or list(outputs[:2])
    # Preserve coverage/radix diversity without giving each width an unbounded
    # cross product. All choices and ancestry are saved in the resulting file.
    buckets = {}
    for row in inputs.values():
        family = ('parent' if row['origin'].startswith('verified-parent') else row['origin'])
        buckets.setdefault((len(row['basis']), family), []).append(row)
    records = []
    seen = set()
    for (width, _family), rows in sorted(buckets.items()):
        rows.sort(key=lambda row: (sum(row['basis']), tuple(sorted(row['basis']))))
        for row in rows[:per_family_width]:
            for right in selected_outputs:
                key = (tuple(sorted(row['basis'])), tuple(sorted(right)))
                if key in seen:
                    continue
                seen.add(key)
                records.append({'input_basis': row['basis'], 'output_basis': right,
                                'input_origin': row['origin'],
                                'radix_variables': width + len(right),
                                'input_residue_count': p,
                                'output_covers_all_quadratic_residues': True})
    return {'format': 'cryptoqubo.compact-square-probe.v1', 'modulus': p,
            'exhaustive': False, 'scope': 'coverage-audited finite structural seeds',
            'output_cover_audit': audit, 'candidate_count': len(records),
            'records': records, 'certificates': []}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--moduli', type=int, nargs='+', default=[29,31,37,41])
    parser.add_argument('--output-directory', type=Path, required=True)
    args = parser.parse_args()
    if any(not 17 <= p <= 41 for p in args.moduli):
        parser.error('this finite probe is limited to moduli 17..41')
    seed = unit_scaled_square_seed(json.loads(args.source.read_text()))
    args.output_directory.mkdir(parents=True, exist_ok=True)
    atomic_json(args.output_directory / 'square13_dyadic_seed.json', seed)
    control = {'modulus': seed['modulus'], 'records': [
        {'input_basis': seed['left_basis'], 'output_basis': seed['right_basis']} ]}
    atomic_json(args.output_directory / 'square13_control_pairs.json', control)
    for p in args.moduli:
        report = structured_pairs(p, seed)
        atomic_json(args.output_directory / f'square{p}_structured_pairs.json', report)
        print(json.dumps({'modulus': p, 'candidates': len(report['records']),
                          'widths': sorted({row['radix_variables'] for row in report['records']})}))


if __name__ == '__main__':
    main()

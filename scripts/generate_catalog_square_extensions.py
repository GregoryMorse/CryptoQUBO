#!/usr/bin/env python3
"""Coverage-audited one-digit extensions of actual square catalog parents.

Both interfaces may receive a coordinate. Output width is not fixed at the
information floor: that prior restriction may exclude much easier separators.
All SAT parents are integer-audited; coverage is cheap, but separator transfer
is a hypothesis tested by the subsequent finite LP descent experiment.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import load_modular_cache
from scripts.construct_leaf_gap_tree import subset_residues
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_compact_square_radices import exact_certificate


def catalog_square_sources():
    result = []
    for (p, _k, square), entry in sorted(load_modular_cache().items()):
        if not square or entry[7] or not 13 <= p <= 32:
            continue
        source = exact_certificate(p, entry[2], entry[4], entry[6], 'catalog-parent-integer-audit')
        if source is None:
            raise ValueError(f'square parent {p} failed independent integer audit')
        result.append(source)
    return result


def one_digit_interfaces(p, source):
    if p <= source['modulus']:
        raise ValueError('catalog grammar only uses smaller parents')
    left, right = tuple(source['left_basis']), tuple(source['right_basis'])
    domain = set(range(p))
    qr = {x*x % p for x in range(p)}
    inputs = [left] if subset_residues(left, p) == domain else []
    inputs.extend((*left, digit) for digit in range(1, p)
                  if subset_residues((*left, digit), p) == domain)
    outputs = [right] if qr <= subset_residues(right, p) else []
    outputs.extend((*right, digit) for digit in range(1, p)
                   if qr <= subset_residues((*right, digit), p))
    inputs.sort(key=lambda basis: (len(basis),
                 abs(basis[-1] - (p-source['modulus'])) if len(basis)>len(left) else 0, basis))
    outputs.sort(key=lambda basis: (len(basis), sum(basis), basis))
    return inputs, outputs


def source_pairs(p, source, maximum=6):
    inputs, outputs = one_digit_interfaces(p, source)
    buckets = defaultdict(list)
    seen = set()
    for left in inputs:
        for right in outputs:
            width = len(left) + len(right)
            if width > 14:
                continue
            orbit = (tuple(sorted(left)), tuple(sorted(right)))
            if orbit in seen:
                continue
            seen.add(orbit)
            buckets[width].append({'input_basis': left, 'output_basis': right,
                                  'parent_modulus': source['modulus'],
                                  'radix_variables': width,
                                  'input_covers_all_residues': True,
                                  'output_covers_all_quadratic_residues': True})
    # Check a few outputs for the closest-gap input, then the next input.
    rows = []
    for width in sorted(buckets):
        by_input = defaultdict(list)
        for row in buckets[width]:
            by_input[row['input_basis']].append(row)
        for candidates in list(by_input.values())[:2]:
            rows.extend(candidates[:3])
        if len(rows) >= maximum:
            break
    return {'modulus': p, 'exhaustive': False, 'scope': 'verified smaller parent plus <=1 digit per interface',
            'coverage_candidate_counts_by_width': {str(k):len(v) for k,v in buckets.items()},
            'candidate_count': min(maximum,len(rows)), 'records': rows[:maximum]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--moduli', type=int, nargs='+', default=[29,31,37,41])
    parser.add_argument('--output-directory', type=Path, required=True)
    args = parser.parse_args()
    if any(not 17 <= p <= 41 for p in args.moduli):
        parser.error('this finite experiment supports target moduli 17..41')
    args.output_directory.mkdir(parents=True, exist_ok=True)
    for source in catalog_square_sources():
        n = source['modulus']
        atomic_json(args.output_directory / f'square{n}_parent.json', source)
        for p in args.moduli:
            if n >= p:
                continue
            pairs = source_pairs(p, source)
            atomic_json(args.output_directory / f'square{p}_from{n}_pairs.json', pairs)
            print(f"n={p} parent={n} checked-candidates={pairs['candidate_count']} coverage-widths={pairs['coverage_candidate_counts_by_width']}")


if __name__ == '__main__':
    main()

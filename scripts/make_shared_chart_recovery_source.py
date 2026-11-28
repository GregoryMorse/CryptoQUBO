#!/usr/bin/env python3
"""Retain an exactly gap-normalized point on two formulas' common zero chart.

This is a feasible rational point, not a claim of LP optimality. Both source
penalties are independently integer-audited; every semantic group must have
a common zero. Generated files feed the existing bounded integer/lattice
recovery lanes without dropping valid representatives or decoder offsets.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.synthesize_grouped_relation_cells import catalog_source
from scripts.promote_streaming_leaf import certificate_records,verified_streaming_entry
from scripts.polish_streaming_fixed_leaf import atomic_json,side_residues,score


def recovery_source(first,second):
    _,_,audit_a = verified_streaming_entry(first)
    _,_,audit_b = verified_streaming_entry(second)
    if (any(first[k] != second[k] for k in ('modulus','target')) or
        any(tuple(first[k]) != tuple(second[k]) for k in ('left_basis','right_basis'))):
        raise ValueError('identical full-residue decoder interfaces and target required')
    if first.get('mode','product') != 'product' or second.get('mode','product') != 'product':
        raise ValueError('product penalties required')
    p = first['modulus']
    left,right = side_residues(first['left_basis'],p),side_residues(first['right_basis'],p)
    lw = len(first['left_basis'])
    zeros = set(audit_a['all_zero_words']) & set(audit_b['all_zero_words'])
    chosen = {}
    for word in sorted(zeros,key=lambda w:(w.bit_count(),w)):
        semantic = (int(left[word & ((1 << lw)-1)]),int(right[word >> lw]))
        chosen.setdefault(semantic,word)
    expected = {tuple(s) for s,_w in audit_a['witnesses']}
    if set(chosen) != expected:
        raise ValueError('common zero chart does not cover all semantic groups')
    gap = audit_b['minimum_invalid_energy']
    if gap is None or gap < 1:
        raise ValueError('a strictly positive exact invalid energy gap is required')
    result = dict(first)
    result.update(format='cryptoqubo.streaming-fixed-transversal.v1',
        status='sat',selected_words=[chosen[s] for s in sorted(chosen)],
        verification=audit_a,
        attempts=[dict(integer=False,continuous_coefficients=[v/gap for v in second['coefficients']],
                       continuous_norm=score(second['coefficients'])[0]/gap,
                       exactly_normalized_invalid_gap=gap,
                       point_is_globally_feasible=True,LP_optimality_claimed=False)],
        method='common exact semantic chart with gap-normalized verified second penalty')
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument('--input',type=Path)
    inputs.add_argument('--self-normalize',action='store_true',help='use the incumbent itself when its exact invalid gap exceeds one')
    parser.add_argument('--catalog-modulus',type=int,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    first = catalog_source(args.catalog_modulus)
    if args.self_normalize:
        second = first
    else:
        certificates = certificate_records(json.loads(args.input.read_text()))
        second = min(certificates,key=lambda c:score(c['coefficients'])[0]/
                     verified_streaming_entry(c)[2]['minimum_invalid_energy'])
    atomic_json(args.output,recovery_source(first,second))


if __name__ == '__main__':
    main()

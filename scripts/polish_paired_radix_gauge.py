#!/usr/bin/env python3
"""Enumerate decoder-preserving pair gauges, without a coefficient solver.

For opposite weights (-w,+w), (a,b) -> (1-b,1-a) leaves the decoded
residue unchanged. It swaps redundant zero-digit words and preserves all
semantic fibers. QUBO literal maxQ can improve, but Ising |h|, |J| and the
physical interaction graph do NOT improve under this gauge transformation.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.promote_streaming_leaf import certificate_records,verified_streaming_entry
from scripts.polish_streaming_fixed_leaf import atomic_json,score
from scripts.search_lifted_square_energy_descent import verified_leaf_candidate


def transform_pair_gauge(coefficients,width,pairs,mask):
    if mask < 0 or mask >= 1 << len(pairs):
        raise ValueError('pair gauge outside the enumerated mask range')
    permutation = list(range(width))
    complemented = [False]*width
    touched = [i for pair in pairs for i in pair]
    if len(set(touched)) != len(touched) or any(not 0 <= i < width for i in touched):
        raise ValueError('gauge pairs must be disjoint existing ports')
    for bit,(a,b) in enumerate(pairs):
        if mask >> bit & 1:
            permutation[a],permutation[b] = b,a
            complemented[a] = complemented[b] = True
    lookup = {(i,j):column for column,(i,j) in enumerate(
        ((i,j) for i in range(width) for j in range(i+1,width)),start=width)}
    q = [0]*len(coefficients)
    q[-1] = int(coefficients[-1])
    for i in range(width):
        q[permutation[i]] += int(coefficients[i])*(-1 if complemented[i] else 1)
        q[-1] += int(coefficients[i])*int(complemented[i])
    for (i,j),column in lookup.items():
        value = int(coefficients[column])
        a,b = permutation[i],permutation[j]
        sign_i,sign_j = (-1 if complemented[i] else 1),(-1 if complemented[j] else 1)
        q[a] += value*sign_i*int(complemented[j])
        q[b] += value*sign_j*int(complemented[i])
        q[lookup[min(a,b),max(a,b)]] += value*sign_i*sign_j
        q[-1] += value*int(complemented[i])*int(complemented[j])
    return tuple(q),permutation,complemented


def polish(payload):
    source = min(certificate_records(payload),key=lambda c:score(c['coefficients']))
    verified_streaming_entry(source)
    if source.get('mode','product') != 'product' or source.get('auxiliary_bits',0):
        raise ValueError('decoder-preserving product gauges require aux=0')
    p = source['modulus']
    left,right = tuple(source['left_basis']),tuple(source['right_basis'])
    pairs = []
    for basis,offset in ((left,0),(right,len(left))):
        if len(basis) % 2 or any((basis[i]+basis[i+1]) % p for i in range(0,len(basis),2)):
            raise ValueError('each radix must consist of adjacent opposite-weight pairs')
        pairs.extend((offset+i,offset+i+1) for i in range(0,len(basis),2))
    if len(pairs) > 10:
        raise ValueError('finite gauge polish is deliberately limited to 1024 masks')
    width = len(left)+len(right)
    incumbent = tuple(source['coefficients'])
    baseline = score(incumbent)
    winner = 0
    for mask in range(1 << len(pairs)):
        q,_permutation,_complemented = transform_pair_gauge(source['coefficients'],width,pairs,mask)
        if score(q) < score(incumbent):
            winner,incumbent = mask,q
    certificate = verified_leaf_candidate(p,left,right,incumbent,0,
        'exhaustive decoder-preserving redundant-zero pair gauges','product',source['target'])
    if certificate is None:
        raise AssertionError('exact pair-gauge winner failed independent full-cube integer audit')
    _q,permutation,complemented = transform_pair_gauge(source['coefficients'],width,pairs,winner)
    if source.get('cell_terms'):
        certificate['cell_terms'] = [dict(kind=term['kind'],
            indices=[permutation[i] for i in term['indices']],
            flips=[int(f)^int(complemented[i]) for i,f in zip(term['indices'],term['flips'])])
            for term in source['cell_terms']]
    certificate.update(coefficient_solver_used=False,structural_solver_used=False,
        uniform_recurrence_proved=False,pair_gauge_mask=winner,decoder_unchanged=True,
        absolute_Ising_fields_and_couplings_unchanged=True,
        interaction_graph_unchanged_up_to_port_permutation=True)
    return dict(format='cryptoqubo.compact-square-probe.v1',status='sat',certificates=[certificate],
        masks_examined=1 << len(pairs),baseline_score=baseline,polished_score=score(incumbent),
        winning_mask=winner,physical_annealer_improvement_claimed=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    result = polish(json.loads(args.source.read_text()))
    result['source'] = str(args.source)
    atomic_json(args.output,result)


if __name__ == '__main__':
    main()

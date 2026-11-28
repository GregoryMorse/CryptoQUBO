#!/usr/bin/env python3
"""Solver-free, fully audited two-form integer recovery on a shared chart.

Two verified penalties with a common zero in every semantic group admit
linear combinations preserving those zeros. Signed combinations must still
pass EVERY cube inequality. Primitive gcd reduction can expose low-height
integer vectors missed by simply clearing an LP vertex's denominators.
This finite two-dimensional search is not a general compiler or optimum proof.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.synthesize_grouped_relation_cells import catalog_source
from scripts.promote_streaming_leaf import certificate_records,verified_streaming_entry
from scripts.polish_streaming_fixed_leaf import atomic_json,features,score,side_residues,thresholds
from scripts.search_lifted_square_energy_descent import verified_leaf_candidate


def primitive_mixture(first,second,a,b):
    if len(first) != len(second):
        raise ValueError('penalty coefficient dimensions must match')
    raw = tuple(a*int(x)+b*int(y) for x,y in zip(first,second))
    divisor = math.gcd(*raw)
    return (None,0) if not divisor else (tuple(x//divisor for x in raw),divisor)


def search_pair(first,second,seconds=15,weight_bound=256,second_bound=16):
    started = time.monotonic()
    _key,_entry,audit = verified_streaming_entry(first)
    verified_streaming_entry(second)
    keys = ('modulus','target','left_basis','right_basis')
    if any(first[k] != second[k] for k in ('modulus','target')) or any(
            tuple(first[k]) != tuple(second[k]) for k in ('left_basis','right_basis')):
        raise ValueError('two penalties must have identical decoder interfaces and target')
    p,target = int(first['modulus']),int(first['target'])
    left,right = tuple(first['left_basis']),tuple(first['right_basis'])
    width = len(left)+len(right)
    if (width > 20 or p > 128 or first.get('mode','product') != 'product'
        or second.get('mode','product') != 'product' or not 0 < seconds <= 60
        or not 1 <= weight_bound <= 256 or not 1 <= second_bound <= 32
        or max(map(abs,(*first['coefficients'],*second['coefficients']))) > 10**6):
        raise ValueError('unsafe finite two-form search dimensions, weights or coefficients')
    x,y = side_residues(left,p),side_residues(right,p)
    ea,eb = np.empty(1 << width,dtype=np.int64),np.empty(1 << width,dtype=np.int64)
    margins = np.empty(1 << width,dtype=np.int8)
    for start in range(0,1 << width,4096):
        words = np.arange(start,min(start+4096,1 << width),dtype=np.uint64)
        _,matrix = features(words,width)
        ea[start:start+len(words)] = matrix @ np.asarray(first['coefficients'],dtype=np.int64)
        eb[start:start+len(words)] = matrix @ np.asarray(second['coefficients'],dtype=np.int64)
        margins[start:start+len(words)] = thresholds(words,x,y,len(left),p,target)
    common_words = np.flatnonzero((ea == 0)&(eb == 0))
    common_semantics = {(int(x[int(w)&((1 << len(left))-1)]),int(y[int(w)>>len(left)])) for w in common_words}
    required = {tuple(semantic) for semantic,_word in audit['witnesses']}
    report = dict(format='cryptoqubo.compact-square-probe.v1',status='unknown',mode='product',
        modulus=p,target=target,certificates=[],baseline_score=score(first['coefficients']),
        shared_zero_semantics=len(common_semantics),required_semantics=len(required),
        coefficient_solver_used=False,scope='finite primitive integer combinations of two fully verified formulas',
        combinations_examined=0,whole_cube_candidates_checked=0,records=[],uniform_recurrence_proved=False)
    if not required <= common_semantics:
        report.update(status='different_zero_charts_not_mixable',seconds=time.monotonic()-started)
        return report
    incumbent = tuple(first['coefficients'])
    seen = {incumbent}
    for b in range(1,second_bound+1):
        for a in range(-weight_bound,weight_bound+1):
            if time.monotonic()-started >= seconds:
                report['stop_reason'] = 'finite_wall_limit'
                break
            if math.gcd(a,b) != 1:
                continue
            report['combinations_examined'] += 1
            candidate,divisor = primitive_mixture(first['coefficients'],second['coefficients'],a,b)
            if candidate is None or score(candidate) >= score(incumbent):
                continue
            for sign in (1,-1):
                trial = tuple(sign*v for v in candidate)
                if trial in seen:
                    continue
                seen.add(trial)
                report['whole_cube_candidates_checked'] += 1
                # Exact coefficient divisibility proves the same divisibility
                # for each 0/1 feature dot product; no floating energy is used.
                energy = sign*(a*ea+b*eb)//divisor
                if np.any(energy < margins):
                    continue
                certificate = verified_leaf_candidate(p,left,right,trial,0,
                    'fully verified shared-chart primitive two-form integer mixtures','product',target)
                if certificate is None:
                    raise AssertionError('two-form energy identity failed independent integer auditing')
                certificate.update(mixture_weights=[sign*a,sign*b],mixture_gcd=divisor,
                    shared_semantic_zero_chart_verified=True,coefficient_solver_used=False)
                incumbent = trial
                report['certificates'] = [certificate]
                report['records'].append(dict(weights=[sign*a,sign*b],divisor=divisor,score=score(trial)))
                break
        if report.get('stop_reason'):
            break
    report.update(status='sat' if report['certificates'] else 'unknown',
                  best_score=score(incumbent),seconds=time.monotonic()-started)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,required=True)
    parser.add_argument('--catalog-modulus',type=int,required=True)
    parser.add_argument('--max-seconds',type=float,default=15)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    payload = json.loads(args.input.read_text())
    source = catalog_source(args.catalog_modulus)
    reports = [search_pair(source,c,args.max_seconds) for c in certificate_records(payload)]
    certificates = [c for r in reports for c in r['certificates']]
    report = dict(format='cryptoqubo.compact-square-probe.v1',status='sat' if certificates else 'unknown',
        modulus=args.catalog_modulus,certificates=certificates,pair_reports=reports,
        coefficient_solver_used=False,source=str(args.input))
    atomic_json(args.output,report)


if __name__ == '__main__':
    main()

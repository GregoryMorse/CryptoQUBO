"""Test COPY routing plus all retained valid source-zero coordinate origins.

No coefficient solver: enumerate finite existing unit witnesses, transform
the complete polynomial exactly, and retain both counted affine digits.
This is NOT a uniform or all-radix search. Positive formulas get full audits.
"""
from pathlib import Path
import argparse
import sys
import time
from collections import Counter
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_offset_routed_inverse_leaf import offset_geometry,wrap_offset
from scripts.search_copy_routing_linear_guard import template
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle,rows
from scripts.polish_streaming_fixed_leaf import atomic_json,score
from sat_qubo.shared_inverse_leaf import restrict_coefficients


def body_gauge(q,word,body_width):
    n=int((len(q)*8-7)**.5-1)//2
    if n*(n+1)//2+1!=len(q) or body_width!=n-2 or not 0<=word<1<<body_width:
        raise ValueError('complete quadratic vector and body-only Boolean gauge required')
    return restrict_coefficients(q,tuple((i,(word>>i)&1,1-2*((word>>i)&1))
        for i in range(n)),n)


def run(output,route='extra'):
    start=time.monotonic();case=offset_geometry(2048,extra_coordinates='first')
    base,_,cell=template(case,route)
    # The router R-C is already nonnegative. The additional guard copy from
    # the previous fixed-body experiment is unnecessary for this identity.
    A,B=case['offset_one_ports'];base=np.asarray(base,dtype=np.int64)
    from itertools import combinations
    pairs=list(combinations(range(case['width']),2))
    base[-1]-=1;base[case['width']+pairs.index((A,B))]+=1
    source_gauge=case['unpinned_case']['verified_zero_origin_gauge']
    choices=[];census=Counter()
    for selected in case['selected']:
        word=selected&((1<<A)-1);q=tuple(map(int,body_gauge(base,word,A)))
        quality=score(q);census[quality[0]]+=1;choices.append((quality,word,q))
    quality,word,q=min(choices)
    gauge=source_gauge^word
    changed=offset_geometry(2048,case['source'],'first',gauge_override=gauge)
    if tuple(changed['seed'])!=tuple(body_gauge(case['seed'],word,A)):
        raise AssertionError('source rechart lost counted-offset polynomial identity')
    _,F,b=rows(changed,changed['selected'])
    if np.any(b) or np.any(F.astype(np.int64)@np.asarray(q)):
        raise AssertionError('rechart lost complete source unit witnesses')
    bad,audit=HalfCubeOracle(changed).scan(q,exact=True)
    if bad:raise AssertionError('nonnegative COPY router failed full recharted cube')
    best=wrap_offset(changed,q,audit)
    report=dict(format='cryptoqubo.offset-routed-inverse-leaf.v1',modulus=2048,
        status='verified_Q2' if score(best['coefficients'])[0]<=2 else 'verified_routed_gauge_above2',
        stop_reason='finite_source_zero_gauges_exhausted',extra_coordinates='first',
        verified_zero_origin_gauge=gauge,seed_source=changed['source'],seed_core_coefficients=changed['seed'],
        best_core_coefficients=q,core_variables=changed['width'],actual_disjoint_variables=best['existing_variables'],
        best_certificate=best,best_score=score(best['coefficients']),routing_cell=cell,
        tested_source_origins=len(choices),core_norm_census=dict(sorted(census.items())),
        body_coordinate_gauge=word,coefficient_solver_used=False,all_offsets_counted=True,
        exact_UNSAT_proved=False,public_catalog_mutated=False,uniform_linear_recurrence_proved=False,
        seconds=time.monotonic()-start)
    atomic_json(output,report)
    print(dict(status=report['status'],route=route,best=report['best_score'],
        tested=len(choices),census=report['core_norm_census'],seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--route',choices=('extra','right'),default='extra')
    a=p.parse_args();run(a.output,a.route)

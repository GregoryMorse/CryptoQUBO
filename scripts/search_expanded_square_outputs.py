"""Bounded aux-free square search with expanded, redundantly covered output.

Inputs and outputs both vary. Rank finite deterministic pools by semantic
representative redundancy, then deduplicate exact affine square gauges.
This is a frontier probe, not an exhaustive radix or QUBO decision.
"""
from pathlib import Path
from itertools import islice
from collections import Counter
import argparse
import hashlib
import json
import random
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.run_affine_square_witness_portfolio import complete_bases,values,normalize,canonical
from scripts.search_affine_square_witness_lp import solve_pair
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_cache import load_modular_cache


def prepare(p,input_width,output_width,census,catalog,maximum=48,seed=0):
    rng=random.Random(7541*p+seed);residues={x*x%p for x in range(p)}
    C=json.loads(census.read_text());cache=load_modular_cache(catalog)
    inputs=set();outputs=set()
    for width,target in((input_width,inputs),(output_width,outputs)):
        for total in(p-1,p,p+1,2*p-1):
            target.update((tuple(b),0)for b in islice(complete_bases(total,width),64))
        target.add((tuple(1<<i for i in range(width)),0))
    for source in C['records']:
        if source['modulus']!=p or source['output_width']!=output_width-1:continue
        old=source['retained_best'][:32];rest=source['retained_best'][32:];rng.shuffle(rest);old+=rest[:32]
        for c in old:
            for digit in range(1,p):
                outputs.add(normalize([*c['basis'],digit],c['offset'],p))
    for(m,k,square),entry in cache.items():
        if not square or m>p:continue
        for basis,target,width in((entry[2],inputs,input_width),(entry[4],outputs,output_width)):
            if len(basis)==width:target.add(normalize(basis,0,p))
            if len(basis)==width-1:
                target.update(normalize([*basis,digit],0,p)for digit in range(1,p))
    inputs=[(L,a)for L,a in sorted(inputs)if all(L)and set(values(L,p,a))==set(range(p))]
    outputs=[(R,b)for R,b in sorted(outputs)if all(R)and residues<=set(values(R,p,b))]
    def right_quality(item):
        R,b=item;c=Counter(values(R,p,b));sizes=[c[x]for x in residues]
        return(-sum(v==1 for v in sizes),min(sizes),sum(sizes),-max(sizes))
    outputs.sort(key=lambda v:(right_quality(v),v),reverse=True)
    best=outputs[:32];rest=outputs[32:];rng.shuffle(rest);outputs_used=best+rest[:32]
    # Input rotations are free candidates. Sampling is explicit; no
    # completeness is inferred from the producer's small minimal census.
    rotated=[]
    for L,a in inputs:
        for offset in dict.fromkeys((a,0,1,(-sum(L)*pow(2,-1,p))%p)):
            rotated.append((L,offset))
    rng.shuffle(rotated);rotated=rotated[:96]
    choices=[]
    for L,a in rotated:
        left=Counter(values(L,p,a))
        for R,b in outputs_used:
            right=Counter(values(R,p,b));domains=[left[x]*right[x*x%p]for x in range(p)]
            quality=(min(domains),-sum(v==1 for v in domains),sum(domains),right_quality((R,b)))
            choices.append((quality,L,R,a,b))
    choices.sort(reverse=True);seen=set();selected=[];per_left=Counter();per_right=Counter()
    for quality,L,R,a,b in choices:
        if per_left[L,a]>=4 or per_right[R,b]>=4:continue
        key=canonical(L,R,a,b,p)
        if key in seen:continue
        seen.add(key);per_left[L,a]+=1;per_right[R,b]+=1
        selected.append(dict(left_basis=list(L),right_basis=list(R),left_offset=a,right_offset=b,quality=quality))
        if len(selected)>=maximum:break
    return selected,dict(input_radices=len(inputs),output_radices=len(outputs),
                         output_radices_sampled=len(outputs_used),rotated_inputs_sampled=len(rotated),
                         raw_pairs_ranked=len(choices),selected_pairs=len(selected),exhaustive=False)


def controls(catalog,output):
    cache=load_modular_cache(catalog);results=[]
    for p in(5,11,13):
        e=cache[p,-1,True]
        r=solve_pair(p,e[2],e[4],0,0,seconds=10,maximum_iterations=256,initial=e[6],preload_trades=True)
        results.append(r);atomic_json(output,dict(status='preloaded_trade_controls_in_progress',records=results))
        if not r.get('coefficients'):raise ValueError('preloading lost known positive control')
    atomic_json(output,dict(status='preloaded_trade_known_positive_controls_passed',records=results))


def run(census,catalog,p,iw,ow,output,seconds=140,pairs=48,pair_seconds=2.5,seed=0):
    if output.exists()or iw+ow>13:raise ValueError('fresh small full-cube portfolio required')
    began=time.monotonic();deadline=began+seconds
    jobs,info=prepare(p,iw,ow,census,catalog,pairs,seed)
    report=dict(status='expanded_square_output_portfolio_running',modulus=p,input_width=iw,output_width=ow,
                variables=iw+ow,physical_auxiliaries=0,preparation=info,
                census_sha256=hashlib.sha256(census.read_bytes()).hexdigest(),
                catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),
                LP_first_unbounded_coefficients=True,preload_exact_rectangle_trades=True,queries=[],
                public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    for job in jobs:
        remaining=deadline-time.monotonic()
        if remaining<.2:break
        r=solve_pair(p,job['left_basis'],job['right_basis'],job['left_offset'],job['right_offset'],
                     seconds=min(remaining,pair_seconds),maximum_iterations=512,seed=seed,
                     preload_trades=True)
        report['queries'].append(r);report['seconds']=time.monotonic()-began;atomic_json(output,report)
        if r.get('coefficients'):
            report['status']='expanded_square_integer_HIT_REQUIRES_independent_audit';break
    if report['status']=='expanded_square_output_portfolio_running':
        report['status']='bounded_expanded_square_output_portfolio_finished_NO_global_negative_claim'
    report.update(seconds=time.monotonic()-began,
                  selected_pair_portfolio_completed=len(report['queries'])==len(jobs),
                  LP_queries=sum(r['LP_queries']for r in report['queries']),
                  status_counts=dict(Counter(r['status']for r in report['queries'])))
    atomic_json(output,report)
    print(p,iw,ow,report['status'],report['LP_queries'],report['seconds'],flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--census',type=Path)
    parser.add_argument('--catalog',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--control',action='store_true')
    parser.add_argument('--modulus',type=int)
    parser.add_argument('--input-width',type=int,default=6)
    parser.add_argument('--output-width',type=int,default=6)
    parser.add_argument('--seconds',type=float,default=140)
    parser.add_argument('--pairs',type=int,default=48)
    parser.add_argument('--pair-seconds',type=float,default=2.5)
    parser.add_argument('--seed',type=int,default=0)
    a=parser.parse_args()
    if a.control:controls(a.catalog,a.output)
    else:run(a.census,a.catalog,a.modulus,a.input_width,a.output_width,a.output,a.seconds,a.pairs,a.pair_seconds,a.seed)

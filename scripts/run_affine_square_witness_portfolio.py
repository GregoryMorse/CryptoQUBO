"""Bounded compact-square portfolio driven by complete compressed outputs."""
from pathlib import Path
from collections import Counter
from itertools import islice
from math import gcd
import argparse,hashlib,json,random,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_affine_square_witness_lp import solve_pair
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_cache import load_modular_cache


def complete_bases(total,width,prefix=(),covered=0):
    remaining=width-len(prefix)
    if not remaining:
        if covered==total:yield prefix
        return
    for w in range(prefix[-1]if prefix else 1,min(covered+1,(total-covered)//remaining)+1):
        if((covered+w+1)<<(remaining-1))-1<total:continue
        yield from complete_bases(total,width,prefix+(w,),covered+w)


def values(basis,p,offset=0):
    out=[offset%p]
    for w in basis:out +=[(v+w)%p for v in out]
    return out


def normalize(basis,offset,p):
    weights=[]
    for w in basis:
        w%=p
        if w>p//2:offset=(offset+w)%p;w=p-w
        weights.append(w)
    return tuple(sorted(weights)),offset%p


def canonical(L,R,a,b,p):
    return min((*normalize([u*w for w in L],u*a,p),*normalize([u*u*w for w in R],u*u*b,p))for u in range(1,p))


def prepare(p,width,covers,catalog,maximum=128,seed=0):
    cache=load_modular_cache(catalog);pool=set()
    for total in(p-1,p,p+1,2*p-1):pool.update(islice(complete_bases(total,width),128))
    binary=tuple((1<<j)%p for j in range(width))
    if all(binary):pool.add(tuple(sorted(binary)))
    for(m,k,square),entry in cache.items():
        if not square or m>p:continue
        old=tuple(entry[2])
        if len(old)==width:pool.add(tuple(sorted(w%p for w in old)))
        if len(old)==width-1:
            for w in range(1,p):
                candidate=tuple(sorted((*old,w)))
                if set(values(candidate,p))==set(range(p)):pool.add(candidate)
    pool=[L for L in sorted(pool)if all(L)and set(values(L,p))==set(range(p))]
    right=[(tuple(c['basis']),c['offset'])for c in covers['retained_best']]
    # All output covers at37/41. At29/31 explicitly retain a diversified
    # bounded sample,not an exhaustive claim about their larger families.
    if len(right)>128:
        rng=random.Random(seed+p);rest=right[32:];rng.shuffle(rest);right=right[:32]+rest[:96]
    candidates=[]
    for L in pool:
        for a in dict.fromkeys((0,1,(-sum(L)*pow(2,-1,p))%p)):
            lc=Counter(values(L,p,a))
            for R,b in right:
                rc=Counter(values(R,p,b));domains=[lc[x]*rc[x*x%p]for x in range(p)]
                quality=(min(domains),sum(domains),-sum(d==1 for d in domains),-max(domains))
                candidates.append((quality,L,R,a,b))
    candidates.sort(reverse=True);chosen=[];seen=set();per_left=Counter();per_right=Counter()
    for quality,L,R,a,b in candidates:
        if per_left[L]>=4 or per_right[R,b]>=max(8,maximum//len(right)+2):continue
        key=canonical(L,R,a,b,p)
        if key in seen:continue
        seen.add(key);per_left[L]+=1;per_right[R,b]+=1
        chosen.append(dict(left_basis=list(L),right_basis=list(R),left_offset=a,right_offset=b,quality=list(quality)))
        if len(chosen)>=maximum:break
    return chosen,dict(input_bases=len(pool),output_cover_count=covers['affine_covers'],output_covers_used=len(right),
        ranked_raw_pairs=len(candidates),retained_pairs=len(chosen),all_radices_NOT_exhausted=True,
        symmetries='Independent literal complementations,permutations,and simultaneous input*u/output*u^2.',
        input_family='Bounded complete-sequence prefixes at totals p-1,p,p+1,2p-1;binary and previous square-input single-digit extensions.')


def run(census,catalog,p,width,output,seconds=100,maximum=128,pair_seconds=.6,seed=0):
    if output.exists()or width+5>13 or not 10<=seconds<=150:raise ValueError('fresh bounded compact-square portfolio required')
    started=time.monotonic();deadline=started+seconds;C=json.loads(census.read_text());cover=next(r for r in C['records']if r['modulus']==p and r['output_width']==5)
    jobs,info=prepare(p,width,cover,catalog,maximum,seed);report=dict(format='cryptoqubo.affine-square-SAT-witness-LP-portfolio.v1',
        status='running',modulus=p,input_width=width,output_width=5,total_variables=width+5,physical_auxiliaries=0,
        census_sha256=hashlib.sha256(census.read_bytes()).hexdigest(),catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),
        preparation=info,queries=[],public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    for i,job in enumerate(jobs):
        remaining=deadline-time.monotonic()
        if remaining<.1:break
        r=solve_pair(p,job['left_basis'],job['right_basis'],job['left_offset'],job['right_offset'],
            seconds=min(pair_seconds,remaining),maximum_iterations=24,seed=seed+i)
        report['queries'].append(r);report['seconds']=time.monotonic()-started;atomic_json(output,report)
        if r.get('coefficients'):
            report['status']='integer_square_frontier_HIT_REQUIRES_independent_audit';break
    if report['status']=='running':report['status']='bounded_affine_square_portfolio_finished_NO_global_negative_claim'
    report.update(seconds=time.monotonic()-started,status_counts=dict(Counter(r['status']for r in report['queries'])),
        selected_pair_portfolio_completed=len(report['queries'])==len(jobs))
    atomic_json(output,report);print(p,width,report['status'],report['status_counts'],'seconds',report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('census','catalog','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--modulus',type=int,required=True);p.add_argument('--input-width',type=int,required=True)
    p.add_argument('--seconds',type=float,default=100);p.add_argument('--pairs',type=int,default=128);p.add_argument('--pair-seconds',type=float,default=.6);p.add_argument('--seed',type=int,default=0)
    a=p.parse_args();run(a.census,a.catalog,a.modulus,a.input_width,a.output,a.seconds,a.pairs,a.pair_seconds,a.seed)

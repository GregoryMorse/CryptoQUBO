"""Compact prime discovery from verified parents using unbounded LP first.

The candidate bank is a finite one-digit grammar, not all radices. A rejected
fixed representative chart never excludes the radix. Every accepted integer
point is checked on the complete cube, including all unused valid minterms.
"""
from pathlib import Path
from itertools import combinations_with_replacement
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache,is_prime_power_modulus
from scripts.polish_streaming_fixed_leaf import (features,side_residues,thresholds,
    common_denominator_candidates,rational_integer_candidate,physical_score,atomic_json)
from scripts.probe_joint_faces_incremental import incremental_lp
from scripts.exactify_fixed_modular_candidate import qubo_energies


def append_options(basis,p):
    """Exact wrapped sumset grammar A union(A+d)=Z/pZ, using bit rotations."""
    mask=(1<<p)-1;reachable=1
    def rotate(bits,shift):
        shift%=p
        return ((bits<<shift)|(bits>>(p-shift)))&mask
    for w in basis:reachable|=rotate(reachable,int(w))
    return [(a,tuple(sorted((*map(int,basis),a))))for a in range(1,p)
            if reachable|rotate(reachable,a)==mask]


def bank(cache,p,max_variables=18):
    result=[];seen=set()
    for parent in(41,43,47,49,53):
        e=cache.get((parent,1,False))
        if not e or e[7]or len(e[2])+len(e[3])+2>max_variables:continue
        candidates=[];local_seen=set()
        for a,L in append_options(e[2],p):
            for b,R in append_options(e[3],p):
                pair=min((L,R),(R,L))
                if pair in seen or pair in local_seen:continue
                candidates.append(dict(parent_modulus=parent,parent_left_basis=list(e[2]),parent_right_basis=list(e[3]),
                    left_added_digit=a,right_added_digit=b,left_basis=list(L),right_basis=list(R),variables=len(L)+len(R)))
                local_seen.add(pair)
        candidates.sort(key=lambda r:(abs(r['left_added_digit']-r['right_added_digit']),
            r['left_basis'],r['right_basis']))
        shared=[r for r in candidates if r['left_basis']==r['right_basis']]
        mixed=[r for r in candidates if r['left_basis']!=r['right_basis']]
        selected=shared[:4]+mixed[:8]
        result.extend(selected)
        seen.update(min((tuple(r['left_basis']),tuple(r['right_basis'])),
                        (tuple(r['right_basis']),tuple(r['left_basis'])))for r in selected)
    return sorted(result,key=lambda r:(r['variables'],r['parent_modulus'],
        r['left_basis']!=r['right_basis'],r['left_basis'],r['right_basis']))


def representatives(values,p,seed):
    rng=np.random.default_rng(seed);chosen={}
    for value in range(1,p):
        words=list(map(int,np.flatnonzero(values==value)))
        words.sort(key=lambda w:(w.bit_count(),w))
        chosen[value]=words[0]if seed==0 else words[int(rng.integers(min(3,len(words))))]
    return chosen


def fixed_chart(p,L,R,seconds=12,seed=0,selected=None):
    n=len(L)+len(R)
    if n>18:raise ValueError('small complete-cube discovery only')
    left=side_residues(L,p);right=side_residues(R,p)
    if set(map(int,left))!=set(range(p))or set(map(int,right))!=set(range(p)):
        raise ValueError('both arithmetic ports must cover every residue')
    if selected is None:
        A=representatives(left,p,seed);B=representatives(right,p,seed+int(seed!=0))
        selected=sorted(A[x]|(B[pow(x,-1,p)]<<len(L))for x in range(1,p))
    words=np.arange(1<<n,dtype=np.uint64);bits,F=features(words,n)
    h=thresholds(words,left,right,len(L),p,1);Z=F[selected]
    answer=incremental_lp(Z,F,h,seconds=seconds,initial=512,batch=512)
    report=dict(modulus=p,left_basis=list(L),right_basis=list(R),variables=n,auxiliary_bits=0,
        selected_words=selected,representative_seed=seed,LP=answer,
        scope='One explicit semantic transversal of one verified-coverage radix pair;not all possible representatives.')
    if 'numeric_coefficients'not in answer:return report
    point=answer['numeric_coefficients'];candidates=[]
    simple=rational_integer_candidate(point,maximum=10**6)
    if simple is not None:candidates.append(simple)
    candidates.extend(common_denominator_candidates(point,Z,maximum=10**6,denominator_limit=1024))
    for q in dict.fromkeys(candidates):
        if np.any(Z.astype(np.int64)@np.asarray(q,dtype=np.int64)):continue
        energy=qubo_energies(bits,q)
        if np.any(energy<h):continue
        zeros=list(map(int,np.flatnonzero(energy==0)))
        semantics={(int(left[w&((1<<len(L))-1)]),int(right[w>>len(L)]))for w in zeros}
        if semantics!={(x,pow(x,-1,p))for x in range(1,p)}:continue
        report.update(status='integer_full_cube_verified_NEEDS_independent_audit',coefficients=list(q),
            physical_score=list(map(int,physical_score(q))),all_zero_words=zeros,
            assignments=1<<n,minimum_invalid_energy=int(energy[h!=0].min()),
            full_arithmetic_coverage_recomputed=True)
        return report
    report['status']='LP_feasible_but_no_small_exact_integer_point_recovered'
    return report


def run(catalog,output,p=83,seconds=120):
    if output.exists():raise ValueError('fresh discovery report required')
    began=time.monotonic();cache=load_modular_cache(catalog);candidates=bank(cache,p)
    if (p,1,False)in cache:raise ValueError('this pilot targets a missing prime leaf')
    records=[];hits=[]
    report=dict(format='cryptoqubo.parent-lift-LP-prime-discovery.v1',modulus=p,
        status='discovery_in_progress',catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),
        implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        candidate_bank=candidates,records=records,integer_candidates=hits,
        coefficients_unbounded_in_feasibility_LP=True,public_catalog_mutated=False,
        full_radix_or_transversal_census_claimed=False)
    for index,row in enumerate(candidates):
        remaining=seconds-(time.monotonic()-began)
        if remaining<12:break
        q=fixed_chart(p,tuple(row['left_basis']),tuple(row['right_basis']),seconds=min(12,remaining-3),seed=0)
        q.update(candidate_index=index,parent_provenance=row);records.append(q)
        if q.get('status')=='integer_full_cube_verified_NEEDS_independent_audit':hits.append(q)
        report.update(seconds=time.monotonic()-began);atomic_json(output,report)
        print(index,row['parent_modulus'],row['variables'],q.get('status',q['LP']['status']),len(q['LP']['iterations']),flush=True)
        if hits:break
    report.update(status='bounded_parent_lift_discovery_complete',seconds=time.monotonic()-began,
        checked_charts=len(records),all_bank_charts_visited=len(records)==len(candidates))
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('catalog','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--modulus',type=int,default=83);p.add_argument('--seconds',type=float,default=120)
    a=p.parse_args();run(a.catalog,a.output,a.modulus,a.seconds)

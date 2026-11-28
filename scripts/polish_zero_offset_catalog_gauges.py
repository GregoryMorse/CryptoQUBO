"""Exact finite zero-offset Boolean gauges,ranked by production catalog policy.

This is a representation polish,not a physical Ising-range/graph improvement.
Only literal flips with zero modular offsets are considered; no new variables
or auxiliary functions are introduced. Candidate records still need auditing.
"""
from pathlib import Path
from itertools import combinations,product
import argparse,hashlib,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache,_entry_record
from sat_qubo.modular_qubo import _assemble_coefficients
from scripts.rechart_square_auxiliary_signs import legacy_to_flat,gauge
from scripts.polish_streaming_fixed_leaf import side_residues,physical_score,atomic_json
from scripts.generate_qubo_mod_cache import cache_entry_score


def legacy_from_flat(q,original,auxiliary):
    n=original+auxiliary
    if len(q)!=n*(n+1)//2+1:raise ValueError('coefficient width mismatch')
    pairs={ij:int(v)for ij,v in zip(combinations(range(n),2),q[n:-1])}
    return tuple(map(int,_assemble_coefficients(original,auxiliary,list(q[:n]),pairs,q[-1])))


def relabel(entry,key,mask):
    p,k,square=key;nx=len(entry[2]);R=entry[4]if square else entry[3]
    original=nx+len(R);na=len(entry[7]);n=original+na
    if not 0<=mask<1<<n:raise ValueError('literal mask outside physical cube')
    flip=[mask>>i&1 for i in range(n)]
    if(sum(w*b for w,b in zip(entry[2],flip))%p
       or sum(w*b for w,b in zip(R,flip[nx:]))%p):raise ValueError('gauge introduces nonzero arithmetic offset')
    q=gauge(legacy_to_flat(entry[6],original,na),flip)
    candidate=list(entry)
    candidate[2]=tuple(w*(1-2*flip[i])%p for i,w in enumerate(entry[2]))
    candidate[4 if square else 3]=tuple(w*(1-2*flip[nx+i])%p for i,w in enumerate(R))
    candidate[6]=legacy_from_flat(q,original,na)
    return candidate,q


def run(catalog,output):
    if output.exists():raise ValueError('fresh immutable candidate report required')
    began=time.monotonic();cache=load_modular_cache(catalog);records=[];tested=0
    for key,e in sorted(cache.items()):
        p,k,square=key
        if k==0 or(not square and k!=1):continue
        nx=len(e[2]);R=e[4]if square else e[3];ny=len(R);na=len(e[7]);n=nx+ny+na
        if n>20:continue
        q=legacy_to_flat(e[6],nx+ny,na);oldphysical=physical_score(q)
        A=[int(w)for w,v in enumerate(side_residues(e[2],p))if v==0]
        B=[int(w)for w,v in enumerate(side_residues(R,p))if v==0]
        winner=(cache_entry_score(e),0,e)
        for a,b,c in product(A,B,range(1<<na)):
            mask=a|(b<<nx)|(c<<(nx+ny));candidate,flat=relabel(e,key,mask);tested+=1
            if physical_score(flat)>oldphysical:continue
            rank=cache_entry_score(candidate)
            if rank<winner[0]:winner=rank,mask,candidate
        if winner[0]>=cache_entry_score(e):continue
        records.append(dict(key=list(key),source_entry=_entry_record(key,e),literal_flip_mask=winner[1],
            proposed_entry=_entry_record(key,winner[2]),old_score=cache_entry_score(e),new_score=winner[0],
            old_physical_score=list(map(int,oldphysical)),
            new_physical_score=list(map(int,physical_score(legacy_to_flat(winner[2][6],nx+ny,na)))),
            legal_masks_examined=len(A)*len(B)*(1<<na),
            proposed_minterms_and_auxiliary_metadata_NOT_yet_rebuilt=True))
    result=dict(format='cryptoqubo.zero-offset-catalog-gauge-polish.v1',status='candidates_require_independent_audit',
        catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),records=records,total_legal_masks=tested,
        production_catalog_mutated=False,coefficient_solver_used=False,
        absolute_Ising_fields_couplers_and_graph_unchanged=True,
        uniform_linear_compiler_proved=False,seconds=time.monotonic()-began)
    atomic_json(output,result);print([(r['key'],r['old_score'],r['new_score'])for r in records],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('catalog','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.catalog,a.output)

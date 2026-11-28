"""Independent Gray-code integer energies and reversed-oracle prime audit.

The producer's feature-matrix evaluator is not used. Gray-code flips update
energy and arithmetic residues directly with Python integers. A second,
reversed-coordinate half-cube audit must agree on every actual zero.
"""
from pathlib import Path
from itertools import combinations
import argparse
import hashlib
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.integer_qubo_rechart import permute_qubo_coordinates
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from scripts.generate_qubo_mod_cache import cache_entry_score
from scripts.publish_conditioned_prime_gains import canonical_entry
from scripts.polish_streaming_fixed_leaf import atomic_json


def gray_audit(q,L,R,p):
    nx=len(L);n=nx+len(R)
    if n>20 or len(q)!=n*(n+1)//2+1 or any(type(v)is not int for v in q):raise ValueError('finite exact flat native QUBO required')
    adjacency=[[]for _ in range(n)]
    for(i,j),v in zip(combinations(range(n),2),q[n:-1]):
        if v:adjacency[i].append((j,v));adjacency[j].append((i,v))
    fields=q[:n].copy();energy=q[-1];word=0;x=y=0;zero_words=[];pairs=set();minimum=None;invalid_min=None
    for index in range(1<<n):
        if index:
            bit=(index&-index).bit_length()-1;delta=1 if not(word>>bit&1)else-1
            energy+=delta*fields[bit]
            for j,value in adjacency[bit]:fields[j]+=delta*value
            word^=1<<bit
            if bit<nx:x=(x+delta*L[bit])%p
            else:y=(y+delta*R[bit-nx])%p
        valid=x*y%p==1
        if energy<int(not valid):raise ValueError(f'invalid native integer energy at word{word}')
        minimum=energy if minimum is None else min(minimum,energy)
        if not valid:invalid_min=energy if invalid_min is None else min(invalid_min,energy)
        if not energy:zero_words.append(word);pairs.add((x,y))
    expected={(a,pow(a,-1,p))for a in range(1,p)}
    if pairs!=expected:raise ValueError('missing modular unit inverse pair')
    return dict(status='verified',integer_arithmetic=True,assignments=1<<n,minimum_energy=minimum,
                minimum_invalid_energy=invalid_min,all_zero_words=sorted(zero_words),covered_semantics=len(pairs))


def residues(weights,p):
    values=[0]
    for w in weights:values.extend([(v+w)%p for v in values])
    return set(values)


def run(candidate,catalog,output):
    raw=candidate.read_bytes();d=json.loads(raw);catalog_hash=hashlib.sha256(catalog.read_bytes()).hexdigest()
    if(d['format']!='cryptoqubo.inequality-metric-prime-recovery.v1'
       or d['status']!='integer_prime_metric_HIT_REQUIRES_independent_replay'
       or d['catalog_sha256']!=catalog_hash or d['auxiliary_bits']
       or d.get('left_offset',0)or d.get('right_offset',0)):
        raise ValueError('source-bound zero-offset integer metric candidate required')
    p=d['modulus'];old=load_modular_cache(catalog)[p,1,False];L=list(old[2]);R=list(old[3]);n=len(L)+len(R)
    if p not in(71,73,79)or L!=d['left_basis']or R!=d['right_basis']or old[4]or old[7]:raise ValueError('reviewed unchanged prime ports required')
    if residues(L,p)!=set(range(p))or residues(R,p)!=set(range(p)):raise ValueError('both interfaces must cover every residue')
    q=d['coefficients'];source=gray_audit(list(old[6]),L,R,p);audit=gray_audit(q,L,R,p)
    case=dict(modulus=p,width=n,left_offset=0,right_offset=0,left_weights=tuple(L+[0]*len(R)),right_weights=tuple([0]*len(L)+R))
    reverse=dict(case,left_weights=tuple(reversed(case['left_weights'])),right_weights=tuple(reversed(case['right_weights'])))
    bad,second=HalfCubeOracle(reverse).scan(permute_qubo_coordinates(q,tuple(reversed(range(n)))),exact=True)
    flip=lambda w:sum((w>>i&1)<<(n-1-i)for i in range(n))
    if bad or second['status']!='verified'or set(map(flip,audit['all_zero_words']))!=set(second['all_zero_words']):raise ValueError('reversed-coordinate oracle disagrees')
    minterms=[(w&((1<<len(L))-1),w>>len(L),0)for w in audit['all_zero_words']]
    entry=(len(L),len(R),L,R,(),minterms,q,[])
    if cache_entry_score(entry)>=cache_entry_score(old):raise ValueError('not a strict catalog improvement')
    report=dict(format='cryptoqubo.independent-metric-prime-gain.v1',status='integer_prime_metric_gain_independently_verified',
        modulus=p,k=1,variables=n,auxiliary_bits=0,left_offset=0,right_offset=0,
        candidate_sha256=hashlib.sha256(raw).hexdigest(),source_catalog_sha256=catalog_hash,
        original_entry=canonical_entry(old),legacy_entry=canonical_entry(entry),
        source_Gray_integer_audit=source,candidate_Gray_integer_audit=audit,reversed_half_cube_integer_audit=second,
        both_full_residue_interfaces_recomputed=True,every_actual_raw_zero_rebuilt=True,
        old_score=cache_entry_score(old),new_score=cache_entry_score(entry),
        producer_feature_evaluator_NOT_used=True,public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,report);print(p,report['old_score'],report['new_score'],flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in('candidate','catalog','output'):parser.add_argument('--'+name,type=Path,required=True)
    a=parser.parse_args();run(a.candidate,a.catalog,a.output)

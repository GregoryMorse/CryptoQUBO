"""Propose zero-bit affine eliminations in finite shared inverse leaves."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG,SHARED_MAXQ2_CATALOG,complement_shared_leaf,inverse_leaf_fingerprint,
    metrics,shared_leaf_rank,verify_shared_leaf,
)
from scripts.certify_dyadic_affine_alias import (
    BinarySpan,affine_product,energy,guarded_elimination,measure,mod_independent_rows,pack,substitute,
)
from scripts.probe_third_phase_alias import primitive_nulls
from scripts.polish_streaming_fixed_leaf import atomic_json


GROUPS = ('entries','binary_controller_variants','coefficient_frontier_variants','adapter_frontier_variants')


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def decoded_poly(leaf):
    n = leaf['variables']
    c,h,J = _zero_auxiliary_terms(leaf['coefficients'],n)
    return ({k:w for k,w in {():c,**{(i,):w for i,w in enumerate(h)},**J}.items() if w},
            [{():leaf[side+'_offset'],**{(i,):w for i,w in enumerate(leaf[side+'_weights']) if w}}
             for side in ('left','right')])


def cube_bits(n,words=None):
    w = np.arange(1<<n,dtype=np.uint64) if words is None else np.asarray(words,dtype=np.uint64)
    return ((w[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)


def shortest_guard(E,n,at,c,u):
    q,forms,guard = guarded_elimination(E,n,at,c,u)
    safe = guard['guard_scale']
    if n>13:
        return q,forms,safe
    # Exhaust this small projected cube for the precise positive margin
    # when the substituted old bit leaves its Boolean domain.
    B = cube_bits(n-1)
    U = forms[at]
    Q = substitute(E,forms)
    K = affine_product(U,(U[0]-1,U[1]))
    k = energy(K,B)
    bad = k>0
    v = energy(Q,B)
    least = max(0,int(np.max((k[bad]-v[bad])//k[bad])) if np.any(bad) else 0)
    candidates = []
    for a in range(least,safe+1):
        R = {term:Q.get(term,0)+a*K.get(term,0) for term in Q.keys()|K.keys()}
        R = {term:x for term,x in R.items() if x}
        m = measure(R,n-1)
        candidates.append(((max(m['maxQ'],abs(R.get((),0))),m['nonzeros'],m['l1']),a,R))
    if not candidates:
        raise AssertionError('full-cube guard exceeds proved analytic scale')
    _,a,w = min(candidates,key=lambda r:r[:2])
    if np.any(v[bad]+a*k[bad]<1):
        raise AssertionError('guard fit did not achieve its claimed gap')
    return w,forms,a


def best_gauge(leaf,B):
    n = leaf['variables']
    E,_ = decoded_poly(leaf)
    P = cube_bits(n) if n<=12 else B
    J = np.zeros((n,n),dtype=np.int64)
    for p,w in E.items():
        if len(p)==2:
            i,j = p
            J[i,j]=J[j,i]=w
    l = np.array([E.get((i,),0) for i in range(n)],dtype=np.int64)
    scores = np.maximum.reduce((np.max(np.abs(P@J+l),axis=1),np.abs(energy(E,P)),
                                np.full(len(P),np.max(np.abs(J)),dtype=np.int64)))
    tied = np.flatnonzero(scores==scores.min())
    zeros = (0,*[sum(int(v)<<i for i,v in enumerate(P[k])) for k in tied[:96]])
    return min((complement_shared_leaf(leaf,w) if w else leaf for w in zeros),key=shared_leaf_rank)


def compress(leaf,B,first_pivot=None):
    Q,D = decoded_poly(leaf)
    m = leaf['modulus']
    ids = list(range(leaf['variables']))
    summary = []
    while B.shape[1]>1:
        n = B.shape[1]
        A = np.c_[np.ones(len(B),dtype=np.int64),B]
        piv = mod_independent_rows(A)
        if len(piv)==n+1:
            break
        ker = primitive_nulls(A,piv)
        if ker is None:
            break
        trials = []
        for h in ker:
            for j,a in enumerate(h[1:]):
                if abs(a)!=1 or (not summary and first_pivot is not None and ids[j]!=first_pivot):
                    continue
                c = -a*h[0]
                u = {k:-a*v for k,v in enumerate(h[1:]) if k!=j and v}
                q,forms,gap = shortest_guard(Q,n,j,c,u)
                d = [substitute(old,forms) for old in D]
                zeros = sum(not any(z.get((i,),0)%m for z in d) for i in range(n-1))
                q0 = measure(q,n-1)
                trials.append(((zeros,max(q0['maxQ'],abs(q.get((),0))),q0['nonzeros'],q0['l1']),j,c,u,q,d,gap))
        if not trials:
            break
        _,j,c,u,q,d,gap = min(trials,key=lambda row:row[0])
        next_B = np.delete(B,j,axis=1)
        if any(np.any((energy(x,B)-energy(y,next_B))%m) for x,y in zip(D,d)) or np.any(energy(q,next_B)):
            raise ValueError('guarded substitution did not preserve chart and decoders')
        summary.append(dict(pivot=ids[j],offset=c,weights={ids[k]:w for k,w in u.items()},guard=gap))
        ids.pop(j)
        Q,D,B=q,d,next_B
    if not summary:
        return None,summary
    n = len(ids)
    offset = [a.get((),0)%m for a in D]
    weights = [tuple(a.get((i,),0)%m for i in range(n)) for a in D]
    p = dict(modulus=m,variables=n,target=1,coefficients=tuple(_zero_auxiliary_vector(Q.get((),0),
             [Q.get((i,),0) for i in range(n)],{k:v for k,v in Q.items() if len(k)==2})),
             left_offset=offset[0],left_weights=weights[0],right_offset=offset[1],right_weights=weights[1],
             auxiliary_bits=sum(not (a or b) for a,b in zip(*weights)),source_variables=leaf['variables'],
             construction_type='integer_affine_care_port_elimination_with_verified_Boolean_guard',
             interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
             parent_affine_elimination_fingerprint=inverse_leaf_fingerprint(leaf),
             uniform_linear_recurrence_proved=False,global_minimality_proved=False)
    return best_gauge(p,B),summary


def scan(path):
    shared = json.loads(path.read_bytes())
    counts = Counter()
    records = []
    seen = set()
    cap_profiles = json.loads(SHARED_MAXQ2_CATALOG.read_bytes())['entries']
    for group in GROUPS:
        for leaf in shared.get(group,()):
            n,m = leaf['variables'],leaf['modulus']
            stamp = inverse_leaf_fingerprint(leaf)
            if n<2 or n>24 or stamp in seen:
                continue
            seen.add(stamp)
            z = leaf.get('verification',{}).get('all_zero_words') or leaf.get('expected_raw_zero_words')
            if not z:
                counts['skipped_missing_chart'] += 1
                continue
            B = cube_bits(n,z)
            if len(BinarySpan(((1<<len(B))-1,*map(pack,B.T))).basis)==n+1:
                counts['full_affine_rank']+=1
                continue
            candidate,stages = compress(leaf,B)
            if candidate is None:
                counts['no_unit_elimination']+=1
                continue
            mc = metrics(candidate)
            pool = [e for g in GROUPS[:3] for e in shared.get(g,()) if e['modulus']==m]
            pool += [e for e in cap_profiles if e['modulus']==m]
            ref = min((e for e in pool if metrics(e)['maxQ']<=mc['maxQ']),key=shared_leaf_rank,default=None)
            useful = not candidate['auxiliary_bits'] and mc['maxQ']<=64 and (
                ref is None or shared_leaf_rank(candidate)<shared_leaf_rank(ref))
            row = dict(modulus=m,parent_group=group,parent_fingerprint=stamp,parent_rank=shared_leaf_rank(leaf),
                       candidate_rank=shared_leaf_rank(candidate),useful=useful,steps=stages)
            print('CAT COMPRESSION',m,group,n,'->',candidate['variables'],mc['maxQ'],'useful',useful,flush=True)
            if useful:
                candidate['verification'] = verify_shared_leaf(candidate)
                candidate['metrics'] = mc
                row['candidate'] = candidate
            records.append(row)
    return dict(status='finite_compact_candidate_scan_verified',source_shared_sha256=digest(path),
                source_maxq2_sha256=digest(SHARED_MAXQ2_CATALOG),counts=dict(counts),records=records,
                scope='Affine dependencies proposed from stored zero graphs; promotion candidates independently verified on the complete native cube, with an explicit coefficient-cap and zero-hidden-bit screen.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    a = p.parse_args()
    if a.output.exists():
        p.error('fresh candidate receipt required')
    atomic_json(a.output,scan(SHARED_CATALOG))


if __name__=='__main__':
    main()

"""Exact-cube integer refit in the guard basis of an affine quotient."""

import argparse
import json
from pathlib import Path
import sys
import time
import warnings

import numpy as np
from scipy.optimize import Bounds,LinearConstraint,milp

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from sat_qubo.modular_cache import _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG,inverse_leaf_fingerprint,metrics,shared_leaf_rank,verify_shared_leaf,
)
from scripts.compress_catalog_affine_ports import cube_bits,decoded_poly,digest
from scripts.certify_dyadic_affine_alias import affine_product,energy,substitute
from scripts.polish_streaming_fixed_leaf import atomic_json


def guard_basis(parent,steps):
    Q,D = decoded_poly(parent)
    terms = [Q]
    retained = list(range(parent['variables']))
    for step in steps:
        pivot = step['pivot']
        new = [i for i in retained if i!=pivot]
        index = {j:i for i,j in enumerate(new)}
        u = step['offset'],{index[int(i)]:v for i,v in step['weights'].items()}
        f = [u if j==pivot else (0,{index[j]:1}) for j in retained]
        terms = [substitute(t,f) for t in terms]
        terms.append(affine_product(u,(u[0]-1,u[1])))
        D = [substitute(d,f) for d in D]
        retained = new
    return terms,D,retained


def combine(polys,coeff):
    values = {}
    for p,a in zip(polys,coeff):
        for k,v in p.items():
            values[k] = values.get(k,0)+int(a)*v
    return {k:v for k,v in values.items() if v}


def make_leaf(parent,n,Q,D):
    m = parent['modulus']
    weights = [tuple(d.get((j,),0)%m for j in range(n)) for d in D]
    return dict(modulus=m,target=1,variables=n,source_variables=parent['variables'],
                left_offset=D[0].get((),0)%m,right_offset=D[1].get((),0)%m,
                left_weights=weights[0],right_weights=weights[1],
                auxiliary_bits=sum(not (a or b) for a,b in zip(*weights)),
                coefficients=tuple(_zero_auxiliary_vector(Q.get((),0),[Q.get((i,),0) for i in range(n)],
                         {k:v for k,v in Q.items() if len(k)==2})),
                construction_type='integer_guard_basis_refit_after_five_affine_eliminations',
                parent_affine_elimination_fingerprint=inverse_leaf_fingerprint(parent),
                interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
                uniform_linear_recurrence_proved=False,global_minimality_proved=False)


def tight_profiles(E):
    """Keep the smallest base energy for each distinct guard signature."""
    idx = np.lexsort(tuple(E.T))
    sorted_E = E[idx]
    start = np.r_[True,np.any(sorted_E[1:,1:]!=sorted_E[:-1,1:],axis=1)]
    return sorted_E[start]


def coeff_matrix(terms):
    return np.array([[p.get(k,0) for p in terms] for k in sorted(set().union(*(p.keys() for p in terms)))],dtype=np.int64)


def solve_profiles(C,G,limit,seconds):
    n = len(C[0])-1
    X = np.vstack((np.c_[G[:,1:],np.zeros(len(G))],np.c_[C[:,1:],-np.ones(len(C))],
                   np.c_[-C[:,1:],-np.ones(len(C))]))
    lower = np.r_[1-G[:,0],np.full(2*len(C),-np.inf)]
    upper = np.r_[np.full(len(G),np.inf),-C[:,0],C[:,0]]
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',message='Unrecognized options detected')
        s = milp(np.r_[np.zeros(n),1],integrality=np.ones(n+1),
                 bounds=Bounds([-512]*n+[0],[512]*n+[limit]),
                 constraints=LinearConstraint(X,lower,upper),options={'time_limit':seconds,'threads':1})
    if s.x is None:
        return None,int(s.status)
    w = np.rint(s.x).astype(np.int64)
    if (np.any(G[:,0]+G[:,1:]@w[:-1]<1) or np.any(np.abs(C[:,0]+C[:,1:]@w[:-1])>w[-1])
            or not 0<=w[-1]<=limit):
        raise ValueError('integer guard fit failed a compressed profile')
    return [1,*map(int,w[:-1])],int(s.status)


def run(res,seconds):
    stamp = digest(SHARED_CATALOG)
    if stamp!=res['source_shared_sha256']:
        raise ValueError('source catalog revision changed')
    m = 59
    src = next(r for r in res['records'] if r['modulus']==m)
    cat = json.loads(SHARED_CATALOG.read_bytes())
    parent = next(r for r in cat[src['parent_group']] if inverse_leaf_fingerprint(r)==src['parent_fingerprint'])
    polys,D,retained = guard_basis(parent,src['steps'])
    n = len(retained)
    if not 1<=n<=19 or not 1<=len(src['steps'])<=6:
        raise ValueError('guard refit memory bound exceeded')
    start = [1,*[r['guard'] for r in src['steps']]]
    P = cube_bits(parent['variables'],parent['verification']['all_zero_words'])[:,retained]
    words = sum(P[:,i]<<i for i in range(n))
    B = cube_bits(n)
    E = np.column_stack([energy(p,B) for p in polys])
    idx = np.ones(len(B),dtype=bool)
    idx[words] = False
    if np.any(E[~idx]) or np.any(E[idx]@start<1):
        raise ValueError('guard-basis replay does not match the exact chart')
    G = tight_profiles(E[idx])
    default = combine(polys,start)
    J = np.zeros((n,n),dtype=np.int64)
    for k,v in default.items():
        if len(k)==2:
            i,j=k
            J[i,j]=J[j,i]=v
    h = np.array([default.get((i,),0) for i in range(n)])
    selected = np.argsort(np.max(np.abs(h+P@J),axis=1),kind='stable')
    trial_words = dict.fromkeys([0,*map(int,words[selected])])
    out = dict(source_shared_sha256=stamp,modulus=m,parent_fingerprint=src['parent_fingerprint'],
               reduced_variables=n,guard_dimension=len(start)-1,unique_tight_cube_rows=len(G),
               full_cube_rows=len(E),attempts=[])
    stop = time.monotonic()+seconds
    cap = 97
    for mask in list(trial_words)[:32]:
        left = stop-time.monotonic()
        if left<=0:
            break
        forms = [(mask>>i&1,{i:1-2*(mask>>i&1)}) for i in range(n)]
        gauged = [substitute(p,forms) for p in polys]
        C = coeff_matrix(gauged)
        w,status = solve_profiles(C,G,cap,max(.01,min(2.5,left)))
        out['attempts'].append(dict(complement_word=mask,solver_status=status,guards=w))
        if w is None:
            continue
        Q = combine(gauged,w)
        leaf = make_leaf(parent,n,Q,[substitute(d,forms) for d in D])
        if leaf['auxiliary_bits']:
            continue
        if np.any(E[idx]@w<1) or np.any(E[~idx]@w):
            raise ValueError('full native cube did not replay')
        leaf['metrics'] = metrics(leaf)
        now = leaf['metrics']['maxQ']
        if now>cap:
            raise ValueError('candidate exceeded its coefficient cap')
        cap = now
        out['candidate'] = leaf
        print('GUARD',n,cap,'gauge',mask,'coefficients',w,flush=True)
        if cap<=64:
            break
    if 'candidate' in out:
        leaf = out['candidate']
        leaf['verification'] = verify_shared_leaf(leaf)
        out['candidate_rank'] = shared_leaf_rank(leaf)
        out['status'] = 'verified'
    else:
        out['status'] = 'no_verified_incumbent'
    out['scope']='Bounded integer refit of a five-dimensional guard basis at selected gauges; any incumbent is full-cube certified. No minimum QUBO or all-gauge infeasibility claim.'
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('receipt',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--seconds',type=int,choices=range(1,46),default=26)
    a = p.parse_args()
    if a.output.exists():
        p.error('fresh fit receipt required')
    d = run(json.loads(a.receipt.read_bytes()),a.seconds)
    atomic_json(a.output,d)
    print('REFIT',d['status'],d.get('candidate_rank'),len(d['attempts']),flush=True)


if __name__=='__main__':
    main()

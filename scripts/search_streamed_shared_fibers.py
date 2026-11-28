"""Bounded streamed finite-cube shared inverse separator with fiber choices."""

import argparse
from itertools import combinations
import json
from pathlib import Path
import sys
import time
import warnings

import numpy as np
from scipy.optimize import Bounds,LinearConstraint,OptimizeWarning,linprog,milp
from scipy.sparse import coo_matrix,csr_matrix,hstack,vstack

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG,inverse_leaf_fingerprint,metrics,shared_leaf_rank,verify_shared_leaf,
)
from scripts.compress_catalog_affine_ports import cube_bits,digest
from scripts.polish_reduced_shared_chart import exact_dual_bound,phase_one
from scripts.polish_streaming_fixed_leaf import atomic_json,features


def fiber_data(leaf,prior,maximum_words):
    n,m = leaf['variables'],leaf['modulus']
    left,right = np.array(leaf['left_weights']),np.array(leaf['right_weights'])
    zeros = {a:w for a,_,w in prior['witnesses']}
    invalid = np.ones(1<<n,dtype='uint8')
    pool = {a:[] for a in zeros}
    for st in range(0,len(invalid),8192):
        w = np.arange(st,min(st+8192,len(invalid)),dtype=np.uint64)
        B = cube_bits(n,w)
        a,b = (leaf['left_offset']+B@left)%m,(leaf['right_offset']+B@right)%m
        valid = a*b%m==1
        invalid[st:st+len(w)] = ~valid
        for p,v in zip(a[valid],w[valid]):
            q = int(v)
            pool[int(p)].append(((q^zeros[int(p)]).bit_count(),q))
    # Preserve at least the previous witness; this is a bounded search
    # menu, not an infeasibility certificate for omitted valid words.
    menu = [tuple(w for _,w in sorted(group)[:maximum_words]) for group in pool.values()]
    if not all(menu):
        raise AssertionError('the decoder lost a unit residue')
    return invalid,menu


def cutting_rows(n,coeff,invalid,existing,*,limit=160,integer=False):
    if integer:
        c,h,pairs = _zero_auxiliary_terms(list(coeff),n)
    else:
        # The canonical QUBO unpacker coerces to integers. Preserve the
        # LP's real values during separation; only MILP rows are exact ints.
        if len(coeff)!=1+n*(n+1)//2:
            raise ValueError('bad relaxed quadratic feature count')
        c,h = coeff[-1],coeff[:n]
        pairs = dict(zip(combinations(range(n),2),coeff[n:-1]))
    pairs = [(i,j,v) for (i,j),v in pairs.items() if v]
    hits = []
    total = 0
    for st in range(0,len(invalid),8192):
        w = np.arange(st,min(st+8192,len(invalid)),dtype=np.uint64)
        bx = (w[:,None]>>np.arange(n,dtype=np.uint64)&1).astype(np.int64)
        E = np.full(len(w),c,dtype=np.int64 if integer else np.float64)
        for i,v in enumerate(h):
            if v:
                E += v*bx[:,i]
        for i,j,v in pairs:
            E += v*bx[:,i]*bx[:,j]
        E -= invalid[st:st+len(w)]
        bad = np.flatnonzero(E < (0 if integer else -1e-7))
        total += len(bad)
        if not len(bad):
            continue
        # Sort at most a chunk, retaining only the worst unseen rows.
        add = [(float(E[i]),int(w[i])) for i in bad if int(w[i]) not in existing]
        hits = sorted(hits+add)[:limit]
    return [w for _,w in hits],total,(hits[0][0] if hits else 0)


def fixed_lp(n,active,zero,invalid,cap,seconds):
    w = np.array(sorted(active),dtype=np.uint64)
    f = features(w,n)[1]
    g = features(np.array(sorted(zero),dtype=np.uint64),n)[1]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',OptimizeWarning)
        lp=linprog(np.zeros(f.shape[1]),A_ub=-f,b_ub=-invalid[w].astype(float),A_eq=g,
                   b_eq=np.zeros(len(g)),bounds=(-cap,cap),method='highs',
                   options={'threads':1,'time_limit':seconds})
    return lp


def certify_fixed_gap(n,active,zero,invalid,cap,seconds):
    keys = np.array(sorted(active|zero),dtype=np.uint64)
    z = np.isin(keys,list(zero))
    eq = np.flatnonzero(z)
    rest = np.flatnonzero(~z)
    X = features(keys,n)[1]
    Y = invalid[keys].astype(np.int64)
    lp = phase_one(X,rest,eq,Y,cap,seconds)
    proof = exact_dual_bound(lp,cap,X,rest,eq,Y[rest])
    if proof is not None:
        for entry in ('inequality_multipliers','zero_multipliers'):
            proof[entry] = [[int(keys[v]),w] for v,w in proof[entry]]
    return proof


def integer_fit(n,active,groups,invalid,cap,seconds):
    pin = {g[0] for g in groups if len(g)==1}
    multi = [g for g in groups if len(g)>1]
    native = np.array(sorted(active|pin|{w for g in multi for w in g}),dtype=np.uint64)
    X = csr_matrix(features(native,n)[1])
    q = X.shape[1]
    movable = np.array([w for g in multi for w in g],dtype=np.uint64)
    s = len(movable)
    clipped = np.full(len(native),np.inf)
    clipped[np.isin(native,list(pin))] = 0
    segments = [hstack((X,csr_matrix((len(native),s))))]
    lo,hi = [invalid[native].astype(float)],[clipped]
    if s:
        M = csr_matrix(features(movable,n)[1])
        big = cap*np.asarray(M.sum(axis=1)).ravel()
        p = np.arange(s)
        segments.append(hstack((M,csr_matrix((big,(p,p)),shape=(s,s)))))
        lo.append(np.full(s,-np.inf)); hi.append(big)
        group_idx = np.repeat(np.arange(len(multi)),[len(g) for g in multi])
        groups_mat = coo_matrix((np.ones(s),(group_idx,p)),shape=(len(multi),s))
        segments.append(hstack((csr_matrix((len(multi),q)),groups_mat)))
        lo.append(np.ones(len(multi)));hi.append(np.full(len(multi),np.inf))
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',message='Unrecognized options detected')
        sol=milp(np.zeros(q+s),integrality=np.ones(q+s),
                 bounds=Bounds([-cap]*q+[0]*s,[cap]*q+[1]*s),
                 constraints=LinearConstraint(vstack(segments).tocsc(),np.concatenate(lo),np.concatenate(hi)),
                 options={'threads':1,'time_limit':seconds,'node_limit':25000})
    if sol.x is None:
        return None,sol
    coeff = np.rint(sol.x[:q]).astype(np.int64)
    if np.any(np.abs(coeff)>cap) or any(np.min(features(np.array(g,dtype=np.uint64),n)[1]@coeff)!=0 for g in groups):
        raise ValueError('integer incumbent does not fulfill the selected fiber menu')
    return coeff,sol


def run(leaf,cap,seconds,menu):
    if not 1<=leaf['variables']<=18 or not 1<=menu<=8 or not 1<=cap<=128:
        raise ValueError('bounded native cube, fiber menu and raw cap required')
    old = verify_shared_leaf(leaf)
    n = leaf['variables']
    invalid,fibers = fiber_data(leaf,old,menu)
    if menu==1:
        # Fixed mode keeps the original complete chosen zero set.
        fibers = [(w,) for w in old['all_zero_words']]
    zero = set(old['all_zero_words'])
    active = {0,(1<<n)-1,*(w^(1<<i) for w in zero for i in range(n))}
    active.update(int(w) for w in np.random.default_rng(0x59).choice(1<<n,128,replace=False))
    if menu==1:
        active -= zero
    stop = time.monotonic()+seconds
    stages = []
    out = dict(modulus=leaf['modulus'],variables=n,raw_cap=cap,full_fibers=len(old['witnesses']),
               all_valid_native_words=int(np.count_nonzero(~invalid.astype(bool))),
               bounded_menu_per_fiber=menu,menu_words=sum(map(len,fibers)),stages=stages)
    phase = 'LP' if menu==1 else 'MILP'
    while time.monotonic()<stop and len(stages)<16 and len(active)<=5200:
        budget = max(.01,min(7,stop-time.monotonic()))
        if phase=='LP':
            fit = fixed_lp(n,active,zero,invalid,cap,budget)
            coeff = fit.x
        else:
            coeff,fit = integer_fit(n,active,fibers,invalid,cap,budget)
        rec = dict(stage=phase,active_rows=len(active),solver_status=int(fit.status),message=str(fit.message))
        stages.append(rec)
        if coeff is None:
            remaining = stop-time.monotonic()
            if fit.status==2 and phase=='LP' and remaining>1:
                proof = certify_fixed_gap(n,active,zero,invalid,cap,min(12,remaining))
                if proof is not None:
                    out.update(status='exact_fixed_witness_gap_bound',certificate=proof)
                    return out
            break
        cut,viol,worst = cutting_rows(n,coeff,invalid,active,integer=phase=='MILP')
        rec.update(violated_cube_rows=viol,added=len(cut),worst_new_deficit=worst)
        if not viol:
            if phase=='LP':
                phase = 'MILP'
                continue
            candidate = {k:leaf[k] for k in ('modulus','variables','target','left_offset','left_weights',
                         'right_offset','right_weights','auxiliary_bits')}
            candidate.update(coefficients=coeff.tolist(),source_variables=n,
                construction_type='streamed_integer_refit_with_bounded_unit_fiber_witnesses',
                parent_affine_elimination_fingerprint=inverse_leaf_fingerprint(leaf),
                interface='two_overlapping_linear_residue_decoders',global_minimality_proved=False,
                uniform_linear_recurrence_proved=False)
            candidate['verification']=verify_shared_leaf(candidate)
            candidate['metrics']=metrics(candidate)
            out.update(candidate=candidate,candidate_rank=shared_leaf_rank(candidate),status='verified')
            return out
        if not cut:
            break  # numerical failure or an already-constrained invalid row
        active.update(cut)
    out['status']='bounded_no_verified_incumbent'
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--cap',type=int,required=True)
    p.add_argument('--seconds',type=int,choices=range(1,46),default=25)
    p.add_argument('--menu',type=int,choices=range(1,9),default=1)
    a = p.parse_args()
    if a.output.exists():
        p.error('fresh native-cube artifact required')
    h = digest(SHARED_CATALOG)
    cat = json.loads(SHARED_CATALOG.read_bytes())
    leaf = next(e for e in cat['coefficient_frontier_variants'] if e['modulus']==59 and
                e['variables']==18 and metrics(e)['maxQ']==98)
    out = run(leaf,a.cap,a.seconds,a.menu)
    out.update(source_shared_sha256=h,parent_fingerprint=inverse_leaf_fingerprint(leaf),
               scope='Exact full-cube positive validation. Negative limited-menu or solver outcomes are not global lower bounds.')
    atomic_json(a.output,out)
    print('STREAM',a.cap,a.menu,out['status'],out.get('candidate_rank'),out['stages'],flush=True)


if __name__=='__main__':
    main()

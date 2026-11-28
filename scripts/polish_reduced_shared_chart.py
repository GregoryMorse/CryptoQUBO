"""Use a bounded integer separator on a small, affine-deflated shared chart."""

import argparse
import json
from pathlib import Path
import sys
import time
import warnings

import numpy as np
from scipy.optimize import Bounds,LinearConstraint,OptimizeWarning,linprog,milp

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG,SHARED_MAXQ2_CATALOG,inverse_leaf_fingerprint,metrics,shared_leaf_rank,verify_shared_leaf,
)
from scripts.compress_catalog_affine_ports import GROUPS,compress,cube_bits,digest
from scripts.certify_dyadic_affine_alias import mod_independent_rows
from scripts.probe_third_phase_alias import primitive_nulls
from scripts.polish_streaming_fixed_leaf import atomic_json,features


def exact_dual_bound(lp,cap,X,rest,zero,minimum):
    """Turn floating phase-I multipliers into a directly checked inequality."""
    if not lp.success:
        return None
    for scale in (10**8,10**10):
        y = np.maximum(0,np.rint(-lp.ineqlin.marginals*scale)).astype(np.int64)
        a = np.rint(lp.eqlin.marginals*scale).astype(np.int64)
        mass = int(y@minimum)
        if mass<=0:
            continue
        for eq in (a,-a):
            R = y@X[rest]+eq@X[zero]
            cost = cap*sum(abs(int(t)) for t in R)
            if cost<mass:
                return dict(gap_upper_numerator=cost,gap_upper_denominator=mass,
                            inequality_multipliers=[[int(w),int(v)] for w,v in zip(rest,y) if v],
                            zero_multipliers=[[int(w),int(v)] for w,v in zip(zero,eq) if v],
                            residual_coefficients=R.tolist())
    return None


def phase_one(X,rest,zero,required,cap,seconds):
    obj = np.r_[np.zeros(X.shape[1]),-1.]
    # HiGHS has a process-global thread scheduler. Use the same limit
    # here as in the subsequent integer model.
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',OptimizeWarning)
        return linprog(obj,A_ub=np.c_[-X[rest],required[rest]],b_ub=np.zeros(len(rest)),
                       A_eq=np.c_[X[zero],np.zeros(len(zero))],b_eq=np.zeros(len(zero)),
                       bounds=[*((-cap,cap) for _ in range(X.shape[1])),(None,None)],method='highs',
                       options={'time_limit':min(4.,seconds/3),'threads':1})


def optimize(candidate,cap,seconds,allow_extra=False):
    """Retain the entire certified reduced zero graph, separate all others."""
    n = candidate['variables']
    if not 3<=n<=12 or not 1<=cap<=64:
        raise ValueError('small full-cube integer model only')
    p = verify_shared_leaf(candidate)
    words = np.arange(1<<n,dtype=np.uint64)
    _,X = features(words,n)
    equal = np.zeros(len(words),dtype=bool)
    equal[p['all_zero_words']] = True
    if allow_extra:
        B = cube_bits(n)
        m = candidate['modulus']
        a = (candidate['left_offset']+B@candidate['left_weights'])%m
        b = (candidate['right_offset']+B@candidate['right_weights'])%m
        Y = (a*b%m!=1).astype(np.int64)
    else:
        Y = (~equal).astype(np.int64)
    if np.any(Y[equal]):
        raise ValueError('forced zero has wrong decoded semantics')
    radius = X.shape[1]
    zero = np.flatnonzero(equal)
    rest = np.flatnonzero(~equal)
    obj = np.zeros(radius)
    lp = phase_one(X,rest,zero,Y,cap,seconds)
    proof = exact_dual_bound(lp,cap,X,rest,zero,Y[rest])
    if proof is not None:
        return None,dict(status='exact_fixed_chart_gap_bound',cap=cap,certificate=proof,allow_extra=allow_extra)
    U = np.full(len(words),np.inf)
    U[equal] = 0
    c = LinearConstraint(X,Y.astype(float),U)
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',message='Unrecognized options detected')
        sol = milp(obj,integrality=np.ones(radius),bounds=Bounds(-cap,cap),constraints=c,
                   options={'time_limit':float(seconds),'threads':1})
    stats = dict(status='unknown_or_no_witness',cap=cap,solver_status=int(sol.status),allow_extra=allow_extra,
                 solver_message=str(sol.message))
    if sol.x is None:
        return None,stats
    w = np.rint(sol.x).astype(np.int64)
    if np.any(np.abs(w)>cap) or np.any(X[zero]@w) or np.any(X[rest]@w<Y[rest]):
        raise ValueError('reported integer incumbent does not pass the exact cube')
    out = dict(candidate,coefficients=w.tolist(),construction_type='integer_refit_after_affine_rank_elimination')
    out['verification'] = verify_shared_leaf(out)
    out['metrics'] = metrics(out)
    stats['status'] = 'verified'
    return out,stats


def choose_witnesses(candidate,cap,seconds):
    """Search the same decoder cube, but require only one zero per unit fiber."""
    n,m = candidate['variables'],candidate['modulus']
    if not 3<=n<=12 or not 1<=cap<=64:
        raise ValueError('small full-cube fiber model only')
    verify_shared_leaf(candidate)
    B = cube_bits(n)
    a = (candidate['left_offset']+B@candidate['left_weights'])%m
    b = (candidate['right_offset']+B@candidate['right_weights'])%m
    invalid = (a*b%m!=1).astype(np.int64)
    good = np.flatnonzero(~invalid.astype(bool))
    bins = {int(u):good[a[good]==u] for u in np.unique(a[good])}
    must = np.array([w[0] for w in bins.values() if len(w)==1],dtype=np.int64)
    rest = np.setdiff1d(np.arange(len(B)),must)
    _,X = features(np.arange(len(B),dtype=np.uint64),n)
    q = X.shape[1]
    stats = dict(cap=cap,any_valid_witness=True,unit_fibers=len(bins),valid_native_words=len(good),
                 unique_fibers=len(must))
    lp = phase_one(X,rest,must,invalid,cap,seconds)
    proof = exact_dual_bound(lp,cap,X,rest,must,invalid[rest])
    if proof is not None:
        return None,dict(stats,status='exact_unique_fiber_gap_bound',certificate=proof)
    movable = [list(map(int,w)) for w in bins.values() if len(w)>1]
    cands = [i for row in movable for i in row]
    s = len(cands)
    if s>1024:
        raise ValueError('bounded native witness menu exceeded')
    U = np.full(len(B),np.inf)
    U[must] = 0
    C = [LinearConstraint(np.c_[X,np.zeros((len(B),s))],invalid,U)]
    if s:
        maxima = cap*X[cands].sum(axis=1)
        C.append(LinearConstraint(np.c_[X[cands],np.diag(maxima)],np.full(s,-np.inf),maxima))
        select = np.zeros((len(movable),q+s))
        off = q
        for i,row in enumerate(movable):
            select[i,off:off+len(row)] = 1
            off += len(row)
        C.append(LinearConstraint(select,1,np.inf))
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',message='Unrecognized options detected')
        sol = milp(np.zeros(q+s),integrality=np.ones(q+s),
                   bounds=Bounds([-cap]*q+[0]*s,[cap]*q+[1]*s),constraints=C,
                   options={'time_limit':float(seconds),'threads':1})
    stats.update(status='unknown_or_no_witness',solver_status=int(sol.status),solver_message=str(sol.message))
    if sol.x is None:
        return None,stats
    coeff = np.rint(sol.x[:q]).astype(np.int64)
    E = X@coeff
    if np.any(np.abs(coeff)>cap) or np.any(E<invalid) or any(np.min(E[rows])!=0 for rows in bins.values()):
        raise ValueError('fiber incumbent failed exact energy and coverage replay')
    out = dict(candidate,coefficients=coeff.tolist(),construction_type='integer_fiber_refit_after_affine_elimination')
    out['verification'],out['metrics'] = verify_shared_leaf(out),metrics(out)
    return out,dict(stats,status='verified')


def run(experiment,modulus,cap,seconds,allow_extra=False,choose_any=False,all_pivots=False):
    current = digest(SHARED_CATALOG)
    if current!=experiment['source_shared_sha256']:
        raise ValueError('source catalog revision changed')
    data = json.loads(SHARED_CATALOG.read_bytes())
    info = next(p for p in experiment['records'] if p['modulus']==modulus)
    old = next(e for e in data[info['parent_group']] if inverse_leaf_fingerprint(e)==info['parent_fingerprint'])
    b = cube_bits(old['variables'],old['verification']['all_zero_words'])
    menu = [None]
    if all_pivots:
        A = np.c_[np.ones(len(b),dtype=np.int64),b]
        ker = primitive_nulls(A,mod_independent_rows(A))
        if ker is None or len(ker)!=1:
            raise ValueError('all-pivot mode expects exactly one confirmed affine dependence')
        tried = info['steps'][0]['pivot']
        menu = [i for i,a in enumerate(ker[0][1:]) if abs(a)==1 and i!=tried]
    stop = time.monotonic()+seconds
    records = []
    for pivot in menu:
        rem = stop-time.monotonic()
        if rem<=0:
            break
        candidate,steps = compress(old,b,first_pivot=pivot)
        if not steps or candidate['auxiliary_bits']:
            continue
        native = max(.01,min(5 if all_pivots else seconds,rem))
        leaf,out = choose_witnesses(candidate,cap,native) if choose_any else optimize(candidate,cap,native,allow_extra)
        out.update(modulus=modulus,affine_eliminations=steps,reduced_chart_variables=candidate['variables'],
               parent_fingerprint=inverse_leaf_fingerprint(old),parent_rank=shared_leaf_rank(old))
        if leaf is not None:
            other = [e for group in GROUPS[:3] for e in data.get(group,()) if e['modulus']==modulus]
            other += [e for e in json.loads(SHARED_MAXQ2_CATALOG.read_bytes())['entries'] if e['modulus']==modulus]
            actual_cap = leaf['metrics']['maxQ']
            reference = min((e for e in other if metrics(e)['maxQ']<=actual_cap),key=shared_leaf_rank,default=None)
            useful = reference is None or shared_leaf_rank(leaf)<shared_leaf_rank(reference)
            out.update(candidate=leaf,useful=useful,candidate_rank=shared_leaf_rank(leaf),
                   reference_rank=shared_leaf_rank(reference) if reference is not None else None)
        print('REFIT',modulus,cap,'pivot',pivot,out['status'],out.get('candidate_rank'),out.get('useful'),flush=True)
        records.append(out)
    return dict(status='finite_affine_deflation_refit',source_shared_sha256=current,records=records,pivot_menu=menu,
                scope='An exact independently checked incumbent is a certificate. Floating LP or time-limited integer failures are not promoted as mathematical lower bounds.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('compression_receipt',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--modulus',type=int,choices=(25,29,37),required=True)
    p.add_argument('--cap',type=int,required=True)
    p.add_argument('--seconds',type=int,choices=range(1,31),default=18)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--allow-extra-valid-zeros',action='store_true')
    mode.add_argument('--choose-any-valid-witness',action='store_true')
    p.add_argument('--all-first-pivots',action='store_true')
    a = p.parse_args()
    if a.output.exists():
        p.error('fresh candidate receipt required')
    result = run(json.loads(a.compression_receipt.read_bytes()),a.modulus,a.cap,a.seconds,
                 a.allow_extra_valid_zeros,a.choose_any_valid_witness,a.all_first_pivots)
    atomic_json(a.output,result)


if __name__=='__main__':
    main()

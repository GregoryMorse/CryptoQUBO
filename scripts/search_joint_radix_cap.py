"""Refit a leaf while selecting all split axes in one bounded master."""

import argparse
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import sys
import time
import warnings

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, OptimizeWarning, linprog, milp
from scipy.sparse import csc_matrix

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.positive_radix_split import parallel_split
from compiler.positive_radix_split_certificate import verify as verify_split
from compiler.projective_qubo import lift_matrix
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, complement_shared_leaf, compile_shared_inverse_leaf,
    inverse_leaf_fingerprint, metrics, shared_leaf_rank, verify_shared_leaf)
from scripts.compress_catalog_affine_ports import digest
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.integerize_flexible_leaf import lazy_integer_fit, routed_cap_ok
from scripts.optimize_projective_leaf import half_rows
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_routed_leaf_separator import FIELDS
from scripts.sweep_native_leaf_gauges import gauge_between


def route_profile(chart, root, L, Z, active, cap, axes, seconds):
    n = chart['variables']
    F,b = half_rows(chart,root,active)
    h = np.isin(np.arange(n),axes).astype(np.int64)
    edge_hit = np.asarray([bool(h[i] or h[j]) for i,j in combinations(range(n),2)])
    lo = np.r_[-cap*(1+h),-cap*(1+edge_hit)]
    hi = np.r_[cap+(cap-2*(n//2+1))*h,cap*(1+edge_hit)]
    rows = np.vstack((np.c_[-F,b],np.c_[L[:-1],np.zeros(len(lo))],np.c_[-L[:-1],np.zeros(len(lo))]))
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',OptimizeWarning)
        fit = linprog(np.r_[np.zeros(L.shape[1]),-1.],A_ub=rows,b_ub=np.r_[np.zeros(len(b)),hi,-lo],
                      A_eq=np.c_[Z,np.zeros(len(Z))],b_eq=np.zeros(len(Z)),
                      bounds=[(None,None)]*L.shape[1]+[(0,128)],method='highs',
                      options={'threads':1,'time_limit':seconds})
    row = dict(axes=axes,lp_status=int(fit.status),active=len(F),margin=None)
    if fit.status==0 and fit.x[-1]>0:
        row['margin'] = float(fit.x[-1])
        return fit.x[:-1]/fit.x[-1],row
    return None,row


def open_integer_fit(chart, root, L, Z, active, seed, cap, deadline, oracle, axes):
    """Bounded HiGHS fallback for one LP-screened routing profile."""
    n, d = chart['variables'], len(seed)
    chosen = set(axes)
    h = np.isin(np.arange(n),axes).astype(np.int64)
    hits = np.fromiter((bool(chosen.intersection(e)) for e in combinations(range(n),2)), dtype=np.int64)
    lo = np.r_[-cap*(1+h),-cap*(1+hits)]
    hi = np.r_[cap+(cap-2*(n//2+1))*h,cap*(1+hits)]
    stamp = (1 << n)-1
    learn, stats = set(), dict(method='highs_fixed_axis_cuts', incumbents=0, selected_axes=axes)
    center = np.rint(seed).astype(np.int64)
    identity = np.eye(d, dtype=np.int64)
    def rows(a):
        return np.c_[a, np.zeros((len(a), d), dtype=np.int64)]
    while deadline-time.monotonic()>.4:
        F, b = half_rows(chart, root, active | learn)
        A = np.vstack((rows(F), rows(Z), rows(L[:-1]), np.c_[identity,-identity],np.c_[-identity,-identity]))
        low = np.r_[b, np.zeros(len(Z)), lo, np.full(2*d,-np.inf)]
        high = np.r_[np.full(len(F),np.inf), np.zeros(len(Z)), hi, center, -center]
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            ans = milp(np.r_[np.zeros(d),np.ones(d)], integrality=np.r_[np.ones(d),np.zeros(d)],
                bounds=Bounds(np.r_[np.full(d,-cap*n),np.zeros(d)],np.r_[np.full(d,cap*n),np.full(d,np.inf)]),
                constraints=LinearConstraint(csc_matrix(A),low,high),
                options={'threads':1,'time_limit':max(.05,deadline-time.monotonic()-.25)})
        stats.update(status=int(ans.status), message=ans.message, learned=len(learn))
        if ans.x is None:
            break
        y = np.rint(ans.x[:d]).astype(np.int64)
        q = L@y
        if np.any(Z@y) or np.any(F@y<b) or not routed_cap_ok(q,n,cap,axes):
            raise ValueError('open solver point failed exact master replay')
        stats['incumbents'] += 1
        bad, audit = oracle.scan(q, exact=True, batch=256, deadline=deadline)
        if bad is None:
            break
        if not bad:
            if audit['status']!='verified' or audit['assignments']!=1<<n:
                raise ValueError('open solver point missed full-cube replay')
            return y, stats, learn
        new = {w^stamp if w>>root&1 else w for w in bad}
        if new <= learn | active:
            raise ValueError('linear-cut round made no progress from an incumbent')
        learn.update(new)
    return None, stats, learn


def run(source, cap, copies, seconds, stamp, guide_path=None, gauge_index=0, rank_limit=0, continuation=None, engine='gurobi'):
    n = source['variables']; m = source['modulus']; root = n-1
    if not 2 <= n <= 18 or source['auxiliary_bits'] or any(
            (2*source[s+'_offset']+sum(source[s+'_weights']))%m for s in ('left','right')):
        raise ValueError('bounded complementary native leaf required')
    mask = (1<<n)-1
    canon = lambda w:min(w,w^mask)
    cert = verify_shared_leaf(source)
    zeros = set(cert['all_zero_words'])
    if not zeros or {w^mask for w in zeros}!=zeros:
        raise ValueError('trusted witness set is not complement invariant')
    exact_guide, denominator = source, 1
    continuation_axes, continuation_gauge = None,None
    if continuation:
        receipt = json.loads(continuation.read_bytes())
        routed = receipt['candidate']
        proof = routed['positive_radix_split']
        verify_split(routed)
        if (receipt['status']!='verified' or routed['modulus']!=m or len(proof['axes'])!=copies
                or proof['complement_word']!=0 or proof['parent']['variables']!=n
                or guide_path is not None or rank_limit or metrics(routed)['maxQ']<=cap):
            raise ValueError('a verified split on this chart at a strictly higher cap is required')
        continuation_axes = tuple(proof['axes'])
        continuation_gauge = gauge_between(source,proof['parent'])
        exact_guide = complement_shared_leaf(proof['parent'],continuation_gauge)
        if not zeros<=set(verify_shared_leaf(exact_guide)['all_zero_words']):
            raise ValueError('previous split did not cover the native required words')
    if guide_path:
        data = json.loads(guide_path.read_bytes())['rational_certificate']
        numerator = data['numerator_leaf']
        if (numerator['modulus'],numerator['variables'],numerator['target'])!=(m,n,1):
            raise ValueError('rational guide is for a different leaf')
        denominator = data['gap_denominator']
        if type(denominator) is not int or denominator<1:
            raise ValueError('positive exact gap must accompany the guide')
        exact_guide = complement_shared_leaf(numerator,gauge_between(source,numerator))
        guide_audit = verify_shared_leaf(exact_guide)
        if not zeros<=set(guide_audit['all_zero_words']) or guide_audit['invalid_semantic_gap']!=denominator:
            raise ValueError('guide missed native witnesses or changed its exact gap')
    def gauge_rank(w):
        v = complement_shared_leaf(exact_guide,w)['coefficients']
        h = np.abs(v[:n]); rounded_bound = cap*denominator
        return np.maximum(h-rounded_bound,0).sum(), max(h), w
    gauges = sorted({canon(w) for w in zeros}, key=gauge_rank)
    gauge = gauges[gauge_index] if continuation_gauge is None else continuation_gauge
    chart = complement_shared_leaf(source,gauge)
    rational = complement_shared_leaf(exact_guide,gauge)
    Q = np.asarray(rational['coefficients'],dtype=np.int64)
    L, subset = lift_matrix(n,root)
    if np.any(L@Q[subset]!=Q):
        raise ValueError('guide is outside the exact projective image')
    zero_half = {canon(w^gauge) for w in zeros}
    Z, b = half_rows(chart,root,zero_half)
    if any(b):
        raise ValueError('at least one required zero has invalid semantics')
    oracle = GrayHalfCubeOracle(dict(chart,width=n))
    near,_ = oracle.scan(Q.astype(float)/(4*denominator),batch=1200)
    active = {canon(w) for w in near}|{canon(w^(1<<i)) for w in zero_half for i in range(n)}
    active -= zero_half
    guide = Q[subset].astype(float)/denominator
    # Slightly greater gap is a better integer center, without treating the
    # floating-point guide as a certificate or adding a proximity constraint.
    if continuation is None:
        guide *= 1.06
    deadline = time.monotonic()+seconds
    profile_log, fits = [],[]
    if rank_limit:
        peak = np.abs((L@guide)[n:-1])/1.06
        edges = tuple(combinations(range(n),2))
        def order(axes):
            mask = set(axes)
            loss = [max(0,v-cap) for e,v in zip(edges,peak) if not mask.intersection(e)]
            return max(loss,default=0),sum(loss),axes
        limit = min(deadline,time.monotonic()+seconds*.40)
        for axes in sorted(combinations(range(n),copies),key=order)[:rank_limit]:
            left = limit-time.monotonic()
            if left<.06:
                break
            seed, row = route_profile(chart,root,L,Z,active,cap,axes,min(left,.8))
            profile_log.append(row)
            if seed is not None and row['margin']>=1-1e-8:
                fits.append((row['margin'],axes,seed))
        fits.sort(key=lambda p:(-p[0],p[1]))
        print('PROFILE',m,copies,len(profile_log),[(axes,gap) for gap,axes,_ in fits[:5]],flush=True)
    else:
        fits.append((None,continuation_axes,guide))
    y,stats,learned = None,{},set()
    fit_log = []
    for k,(gap,axes,seed) in enumerate(fits[:4]):
        left = deadline-time.monotonic()
        if left<.2:
            break
        local_deadline = deadline if rank_limit==0 else min(deadline,time.monotonic()+max(5,left/(min(4,len(fits))-k)))
        if axes is not None and gap is not None:
            # Retain legal cuts across all profiles, since only budgets change.
            bad,_ = oracle.scan(L@seed,batch=512,deadline=local_deadline)
            if bad:
                active.update(canon(w) for w in bad)
            seed = seed*min(1.04,(1+gap)/2)
        if engine=='highs':
            y,stats,new = open_integer_fit(chart,root,L,Z,active,seed,cap,local_deadline,oracle,axes)
        else:
            y,stats,new = lazy_integer_fit(chart,root,L,Z,active,seed,cap,local_deadline,oracle,centered=True,
                                           copy_budget=copies,fixed_axes=axes)
        stats['fixed_axes'] = axes
        fit_log.append(stats)
        active.update(new)
        learned.update(new)
        if y is not None:
            break
    report = dict(status='bounded_no_verified_split',modulus=m,copies=copies,cap=cap,
                  source_shared_sha256=stamp,parent_fingerprint=inverse_leaf_fingerprint(source),
                  guide=guide_path.as_posix() if guide_path else None,guide_gap=denominator,gauge=gauge,
                  previous_split=continuation.as_posix() if continuation else None,
                  normalized_guide_pair_cap=str(Fraction(int(np.max(np.abs(Q[n:-1]))),denominator)),
                  active_words=sorted(active|learned),trial=stats,route_profile_screen=profile_log,
                  integer_routes=fit_log,candidate=None)
    if y is not None:
        q = (L@y).tolist()
        parent = {**{k:chart[k] for k in FIELDS},'coefficients':q}
        parent_audit = verify_shared_leaf(parent)
        axes = tuple(stats['selected_axes'])
        if not routed_cap_ok(q,n,cap,axes) or not zero_half<=set(parent_audit['all_zero_words']):
            raise ValueError('refitted parent missed witness or constructive cap requirements')
        child, stages = min((parallel_split(parent,axes,rounding_sign=s,euler=mode)
                             for mode in (False,True) for s in (-1,1)),
                            key=lambda p:shared_leaf_rank(p[0]))
        child.update(source_variables=n,forced_coordinate_copies=copies,positive_radix_split_stages=stages,
                     construction_type='joint_split_selector_and_projective_coefficient_fit',
                     positive_radix_split=dict(parent=parent,parent_fingerprint=inverse_leaf_fingerprint(parent),
                                               axes=axes,complement_word=0))
        child['verification'] = verify_split(child)
        child['metrics'] = metrics(child)
        if child['metrics']['maxQ']>cap or child['auxiliary_bits']:
            raise ValueError('solver-free split violated its proved coefficient budget')
        report.update(status='verified',profiles=[dict(axes=axes,gauge=gauge)],candidate=child)
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output', type=Path)
    p.add_argument('--modulus', type=int, choices=(59,61,67), default=67)
    p.add_argument('--cap', type=int, choices=range(20,97), default=64)
    p.add_argument('--copies', type=int, choices=range(1,5), required=True)
    p.add_argument('--guide',type=Path)
    p.add_argument('--gauge-index',type=int,choices=range(6),default=0)
    p.add_argument('--seconds',type=int,choices=range(1,101),default=60)
    p.add_argument('--rank-limit',type=int,choices=range(161),default=0,
                   help='screen ranked fixed-axis profiles before fitting a few integer masters')
    p.add_argument('--continue-split',type=Path,help='lower the cap starting from an independently verified split')
    p.add_argument('--engine',choices=('gurobi','highs'),default='gurobi')
    a = p.parse_args()
    if a.output.exists():
        p.error('fresh receipt required')
    if a.engine=='highs' and not (a.rank_limit or a.continue_split):
        p.error('HiGHS fallback requires preselected routing profiles')
    stamp = digest(SHARED_CATALOG)
    report = run(compile_shared_inverse_leaf(a.modulus),a.cap,a.copies,a.seconds,stamp,a.guide,a.gauge_index,
                 a.rank_limit,a.continue_split,a.engine)
    if digest(SHARED_CATALOG)!=stamp:
        raise ValueError('catalog changed during joint fit')
    print(report['status'],report['trial'],None if report['candidate'] is None else report['candidate']['metrics'],flush=True)
    atomic_json(a.output,report)


if __name__=='__main__':
    main()

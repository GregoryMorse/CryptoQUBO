"""Refit the packet's off-promise raw-only polynomial without changing its promise."""

import argparse
from itertools import combinations
import json
import math
from pathlib import Path
import sys
import warnings

import numpy as np
from scipy.optimize import OptimizeWarning, linprog
from scipy.sparse import csr_matrix, eye, hstack, vstack

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from scripts.compile_ternary_joint_window import assemble, select_packet
from scripts.fit_ternary_native_packet import lift_features, replay
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.screen_ternary_packet_mixed_support import exact_projector, tensor_differences


def signed_bond_system(p,n,full):
    """Return raw coefficients and the signed-space bond map with hidden terms fixed."""
    d=p+n
    full_pairs={e:d+i for i,e in enumerate(combinations(range(d),2))}
    raw_pairs=list(combinations(range(p),2))
    columns={pair:p+i for i,pair in enumerate(raw_pairs)}
    selectors=tuple(range(p))+tuple(full_pairs[e] for e in raw_pairs)+(len(full)-1,)
    rdim=len(selectors)
    A=np.zeros((len(raw_pairs)+p,rdim),dtype=np.int8)
    offset=np.zeros(len(A),dtype=np.int64)
    for i,(u,v) in enumerate(raw_pairs):
        A[i,p+i]=1
    for u in range(p):
        row=len(raw_pairs)+u
        A[row,u]=2
        for v in range(p):
            if v!=u:
                A[row,columns[tuple(sorted((u,v)))]]=1
        offset[row]=sum(full[full_pairs[u,v]] for v in range(p,d))
    return selectors,csr_matrix(A),offset


def integral_kernel(A):
    """Eliminate unit pivots and return exact small integer moves.

    A stopped pivot search is allowed: any remaining column not seen by the
    residual constraints is already a safe free direction. No completeness
    assertion is needed unless all rows reduce to zero.
    """
    R=A.copy().astype(np.int64)
    used_r=np.zeros(len(R),dtype=bool)
    used_c=np.zeros(R.shape[1],dtype=bool)
    pivots=[]
    active_rows=np.flatnonzero(np.any(R,axis=1))
    for _ in range(min(R.shape)):
        rows=active_rows[~used_r[active_rows]];cols=np.flatnonzero(~used_c)
        ids=R[np.ix_(rows,cols)]
        i,j=np.nonzero(abs(ids)==1)
        if not len(i):
            break
        rw=np.count_nonzero(ids,axis=1);cw=np.count_nonzero(ids,axis=0)
        k=int(np.argmin((rw[i]-1)*(cw[j]-1)))
        a,b=int(rows[i[k]]),int(cols[j[k]])
        R[a]*=R[a,b]
        nonzero=np.flatnonzero(R[:,b]); targets=nonzero[nonzero!=a]
        if np.max(np.abs(R),initial=0)>2**26:
            raise ValueError('unsafe growth in integral nullspace elimination')
        R[targets]-=R[targets,b,None]*R[a]
        used_r[a]=True;used_c[b]=True
        pivots.append((a,b))
    free=np.flatnonzero(~used_c&~np.any(R[~used_r],axis=0))
    B=np.zeros((R.shape[1],len(free)),dtype=np.int64)
    B[free,np.arange(len(free))]=1
    for a,b in pivots:
        B[b]=-R[a,free]
    if np.any(A@B):
        raise ValueError('integral move is not in the original feature nullspace')
    return B,free,len(pivots),int(np.count_nonzero(np.any(R[~used_r],axis=1)))


def fit(exact,source,seconds,field_weight):
    prior,_,_,X,O,seed,invalid=select_packet(exact,source)
    original=prior['coefficients'];gap=prior['unit_gap_numerator']
    rdim=X.shape[1]*(X.shape[1]+1)//2+1
    _,_,pts,_,_,_=exact_projector(X)
    F=tensor_differences(lift_features(X))
    E=F[pts]
    coords,A,off=signed_bond_system(X.shape[1],O.shape[1],original)
    r0=np.asarray([original[i] for i in coords],dtype=np.int64)
    right=E@r0
    kernel,free,pivots,remaining=integral_kernel(E)
    if not len(free):
        return dict(status='no_integral_directions'),None
    k=A.shape[0]
    base=A@r0+off
    rhs=np.r_[-base,base]/gap
    C=csr_matrix(A@kernel)
    M=vstack((hstack((C,-eye(k))),hstack((-C,-eye(k)))),format='csr')
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',OptimizeWarning)
        opt=linprog(np.r_[np.zeros(len(free)),np.ones(k-X.shape[1]),np.full(X.shape[1],field_weight)],
                    A_ub=M,b_ub=rhs,bounds=[(None,None)]*len(free)+[(0,None)]*k,
                    method='highs-ipm',options={'threads':1,'time_limit':seconds})
    report=dict(status='bounded_unresolved',lp_status=int(opt.status),field_weight=field_weight,
                source_gap=gap,certified_equalities=len(E),raw_variables=rdim,
                unit_pivots=pivots,residual_rows=remaining,certified_directions=len(free))
    if not opt.success:
        return report,None
    report['normalized_optimized_bond_objective']=float(opt.fun)
    report['normalized_previous_bond_objective']=float(np.r_[np.ones(k-X.shape[1]),np.full(X.shape[1],field_weight)]
        @ np.abs(A@r0+off)/gap)
    steps=np.rint(opt.x[:len(free)]*gap).astype(np.int64)
    if int(np.max(np.abs(kernel),initial=0))*sum(abs(int(v)) for v in steps)>=1<<56:
        raise ValueError('polish update exceeded exact replay limits')
    rr=r0+kernel@steps
    if np.any(F@rr!=F@r0):
        raise ValueError('refit altered the raw-only promised polynomial')
    final_gap=gap
    q=list(map(int,original))
    for i,v in zip(coords,rr,strict=True):
        q[i]=int(v)
    g=math.gcd(final_gap,*q)
    q=[x//g for x in q];final_gap//=g
    if not replay(X,O,seed,invalid,q,final_gap):
        raise ValueError('polished packet did not pass exact replay')
    candidate=dict(prior,coefficients=q,unit_gap_numerator=final_gap,integer_maxQ=max(map(abs,q)),
                   preservation='exact raw feature projection on all 729 input words')
    report.update(status='verified_raw_refit',records=[candidate])
    compiled=assemble(report,source,guard_strategy='context')
    report['compiled_score']=dict(compiled['metrics'],gap=final_gap,
                                  normalized_maxQ=compiled['metrics']['maxQ']/final_gap)
    return report,compiled


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('exact','source','output'):
        p.add_argument(name,type=Path)
    p.add_argument('--compiled',type=Path)
    p.add_argument('--seconds',type=int,choices=range(1,46),default=15)
    p.add_argument('--field-weight',type=int,choices=range(1,11),default=1)
    a=p.parse_args()
    if a.output.exists() or (a.compiled and a.compiled.exists()):
        p.error('fresh output required')
    report,leaf=fit(json.loads(a.exact.read_bytes()),json.loads(a.source.read_bytes()),a.seconds,a.field_weight)
    atomic_json(a.output,report)
    if leaf and a.compiled:
        atomic_json(a.compiled,leaf)
    print({k:v for k,v in report.items() if k!='records'},flush=True)

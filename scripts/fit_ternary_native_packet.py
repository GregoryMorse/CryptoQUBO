"""Cutting-plane feasibility on all promised eight-bit states of a joint packet."""

import argparse
from fractions import Fraction
from itertools import combinations
import json
import math
from pathlib import Path
import sys
import time
import warnings

import numpy as np
from scipy.optimize import linprog, OptimizeWarning
from scipy.sparse import csr_matrix

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_joint_ternary_sum_guides import borrowed_ports, care_samples


def lift_features(X):
    i,j=np.triu_indices(X.shape[1],1)
    return np.c_[X,X[:,i]*X[:,j],np.ones(len(X),dtype=X.dtype)]


def prepare(profile, row):
    raw, old, total = care_samples(True)
    X = raw.astype(np.int64)
    keeps, removed = profile['kept'], profile['removed']
    source_w=np.tile([-1,1,3],3)
    affine=sum(-2+X[:,4*i+1]-X[:,4*i+3] for i in range(3))
    if np.any(affine+old@source_w!=total):
        raise ValueError('native affine readout does not reconstruct the product sum')
    rem=old[:,removed]@source_w[removed]%9
    O=((np.arange(256)[:,None]>>np.arange(8))&1).astype(np.int64)
    weights=np.r_[source_w[keeps],row['weights']].astype(np.int64)
    dec=(affine[:,None]+row['offset']+O@weights)%9
    invalid=dec!=total[:,None]%9
    correct=np.asarray(row['code'])[rem]
    native = np.column_stack((old[:,keeps],(correct[:,None]>>np.arange(3))&1))
    seed=native@(1<<np.arange(8))
    if np.any(correct<0) or np.any(invalid[np.arange(len(X)),seed]):
        raise ValueError('canonical section violates the joint affine readout')
    return X,O,seed,invalid


def energies(X,O,q):
    p,j=X.shape[1],O.shape[1]
    d=p+j
    J=np.zeros((d,d),dtype=q.dtype)
    ix,iy=np.triu_indices(d,1)
    J[ix,iy]=q[d:-1]
    A=X@q[:p] + ((X@J[:p,:p])*X).sum(axis=1)+q[-1]
    B=O@q[p:d] + ((O@J[p:,p:])*O).sum(axis=1)
    return A[:,None]+B+(X@J[:p,p:])@O.T


def replay(X,O,seed,invalid,q,gap):
    if type(gap) is not int or gap<1 or any(type(k) is not int for k in q):
        raise ValueError('need exact integer coefficients and positive integer gap')
    if sum(map(abs,q))>=1<<61:
        raise ValueError('integer packet replay would risk overflow')
    E=energies(X,O,np.array(q,dtype=np.int64))
    return (not np.any(E<0) and not np.any(E[invalid]<gap)
            and not np.any(E[np.arange(len(X)),seed]))


def rational_recovery(q,X,O,seed,invalid):
    for cap in (16,256,4096,65536):
        parts=[Fraction(float(v)).limit_denominator(cap) for v in q]
        denom=math.lcm(*(v.denominator for v in parts))
        V=[v.numerator*(denom//v.denominator) for v in parts]
        if sum(map(abs,V))<1<<53 and replay(X,O,seed,invalid,V,denom):
            return V,denom
    return None


def fit(profile,row,seconds):
    deadline=time.monotonic()+seconds
    X,O,seed,invalid=prepare(profile,row)
    z=csr_matrix(lift_features(np.c_[X,O[seed]].astype(np.int8)),dtype=float)
    active={(i,int(w)^1<<k) for i,w in enumerate(seed) for k in range(8)}
    events=[]
    report=dict(removed=profile['removed'],codec=row['weights'],offset=row['offset'],
                promised_assignments=int(invalid.size),borrowed_features=X.shape[1]-12,
                column_count=z.shape[1],iterations=events,status='bounded_unresolved')
    for step in range(24):
        remain=deadline-time.monotonic()
        if remain<.25 or len(active)>18000:
            break
        p,w=np.asarray(sorted(active),dtype=np.int64).T
        F=lift_features(np.c_[X[p],O[w]].astype(np.int8))
        A=csr_matrix(F,dtype=float)
        del F
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',OptimizeWarning)
            r=linprog(np.zeros(A.shape[1]),A_ub=-A,b_ub=-invalid[p,w].astype(float),A_eq=z,
                      b_eq=np.zeros(len(X)),bounds=(None,None),method='highs',
                      options={'threads':1,'time_limit':max(.1,deadline-time.monotonic())})
        event=dict(rows=len(active),lp_status=int(r.status))
        events.append(event)
        if r.status==2:
            report['status']='lp_rejected_on_active_rows_not_exact_certified'
            break
        if not r.success:
            break
        E=energies(X,O,r.x)
        violations=invalid-E
        event['violations']=int(np.count_nonzero(violations>1.e-7))
        if not event['violations']:
            qr=rational_recovery(r.x,X,O,seed,invalid)
            if qr:
                Q,gap=qr
                report.update(status='exact_positive_on_promised_core_words',coefficients=Q,
                              raw_gap=gap,integer_maxQ=max(map(abs,Q)),borrowed_ports=borrowed_ports(),
                              readout_profile=profile['kept'],readout_weights=row['weights'],
                              readout_offset=row['offset'],state_word_by_residual=row['code'])
            else:
                report['status']='positive_numerical_not_replayed'
            break
        flat=violations.ravel()
        pos=np.flatnonzero(flat>1.e-7)
        selected=pos[np.argsort(-flat[pos])[:640]]
        old=len(active)
        active.update((int(idx//len(O)),int(idx%len(O))) for idx in selected)
        if len(active)==old:
            raise ValueError('violated active inequality in LP')
    return report


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--seconds',type=int,choices=range(1,16),default=6)
    args=p.parse_args()
    if args.output.exists():
        p.error('fresh output required')
    prior=json.loads(args.source.read_bytes())
    out=dict(status='running',source=args.source.as_posix(),records=[])
    for profile in prior['removed_profiles']:
        for row in profile['records']:
            if row['status']!='relaxed_survivors':
                continue
            result=fit(profile,row,args.seconds)
            out['records'].append(result)
            atomic_json(args.output,out)
            print(result['removed'],result['offset'],result['status'],result['iterations'],flush=True)
    out['status']='finished'
    atomic_json(args.output,out)


if __name__=='__main__':
    main()

"""Refit the combined packet and guards inside its certified sparse envelope."""

import argparse
from itertools import combinations
import json
from pathlib import Path
import sys
import time
import warnings

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from scripts.compile_ternary_joint_window import lift_complement, select_packet
from scripts.fit_ternary_native_packet import lift_features, replay
from scripts.optimize_ternary_packet_guards import GuardOracle, evaluate, scope
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.polish_ternary_packet_raw import integral_kernel, signed_bond_system


def search(exact, source, certificate, cap, seconds, *, near=False, prior=None):
    row,_,_,X,O,seed,invalid=select_packet(exact,source)
    old=np.asarray(row['coefficients'],dtype=np.int64)
    guards=tuple(certificate['guard_coefficients'])
    weights=certificate['weights']
    d=X.shape[1]+O.shape[1]; raw=X.shape[1]
    if row['unit_gap_numerator']!=1:
        raise ValueError('fixed unit-gap packet required')
    base=old+np.asarray(weights,dtype=np.int64)@np.asarray(guards,dtype=np.int64)
    unit=np.sum(guards,axis=0,dtype=np.int64)
    # New pairs are allowed inside an existing guard scope, but not across
    # its clique boundary. Thus no new separator width is needed for replay.
    pairs=list(combinations(range(d),2))
    allowed={e for e,v in zip(pairs,base[d:-1],strict=True) if v}
    allowed.update(e for g in guards for e in combinations(scope(g,d),2))
    loc,*_=signed_bond_system(raw,d-raw,old)
    cols=[i for i,c in enumerate(loc) if c<d or c==len(old)-1 or pairs[c-d] in allowed]
    loc=[loc[i] for i in cols]
    F=lift_features(X)[:,cols].astype(np.int64)
    K,_,pivots,left=integral_kernel(np.unique(F,axis=0))
    if not K.size or np.any(F@K):
        raise ValueError('no safe raw integer movements')
    directions=np.zeros((len(old),K.shape[1]),dtype=np.int64)
    directions[loc]=K
    signed=lambda q:np.array(lift_complement(q,d)[d+1:-1],dtype=np.int64)
    bonds=np.column_stack([signed(k) for k in directions.T]); b=signed(base)
    nonzero=np.any(bonds,axis=1)|(b!=0);bonds,b=bonds[nonzero],b[nonzero]
    k=K.shape[1]
    def augment(mat):
        return np.c_[mat,np.zeros_like(mat)] if near else mat
    bounded=LinearConstraint(augment(bonds),-cap-b,cap-b)
    proximity=[]
    objective=np.zeros(k); integral=np.ones(k)
    lower=np.full(k,-48.); upper=np.full(k,48.)
    if near:
        # Avoid arbitrary far-away nullspace moves between separation calls.
        eye=np.eye(k)
        proximity=[LinearConstraint(np.r_[np.c_[eye,-eye],np.c_[-eye,-eye]],-np.inf,0)]
        objective=np.r_[objective,np.ones(k)]; integral=np.r_[integral,np.zeros(k)]
        lower=np.r_[lower,np.zeros(k)]; upper=np.r_[upper,np.full(k,48.)]
    unique={}; events=[]
    def cut(w):
        if w in unique:
            return False
        x=tuple((w>>i)&1 for i in range(d))
        f=np.array([*x,*(x[i]*x[j] for i,j in pairs),1],dtype=np.int64)
        unique[w]=(f@directions,1-int(f@base))
        return True
    for ev in certificate['events']:
        if ev.get('off_promise_minimum',{}).get('energy',1)<1:
            cut(ev['off_promise_minimum']['word'])
    if prior:
        for ev in prior['events']:
            if ev.get('off',{}).get('energy',1)<1:
                cut(ev['off']['word'])
    best=None;stop=time.monotonic()+seconds
    while stop-time.monotonic()>.3:
        cut_mat=np.array([a for a,_ in unique.values()]).reshape(-1,K.shape[1])
        rhs=np.array([a for _,a in unique.values()])
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            opt=milp(objective,integrality=integral,bounds=Bounds(lower,upper),
                     constraints=[bounded,*proximity,LinearConstraint(augment(cut_mat),rhs,np.inf)],
                     options={'time_limit':min(6.,stop-time.monotonic()),'threads':1})
        ev=dict(status=int(opt.status),cut_count=len(unique))
        events.append(ev)
        if opt.x is None:
            break
        step=np.rint(opt.x[:k]).astype(np.int64)
        fit=base+directions@step
        if np.abs(b+bonds@step).max()>cap or np.any(cut_mat@step<rhs):
            raise ValueError('rounded incumbent does not satisfy exact master')
        q=(fit-unit).tolist()
        oracle=GuardOracle(q,guards,d)
        good,bad=oracle.minimum([1]*len(guards))
        ev.update(on=good,off=bad,elimination_width=oracle.width,step_l1=int(np.abs(step).sum()))
        if good is None or good['energy']!=0 or bad is None:
            raise ValueError('combined packet lost a domain branch')
        if bad['energy']>=1:
            if not replay(X,O,seed,invalid,q,1):
                raise ValueError('raw refit altered the promised relation')
            best=q
            break
        if not cut(bad['word']):
            raise ValueError('exact separator repeated an incumbent cut')
    out=dict(status='verified' if best is not None else 'unresolved',signed_pair_cap=cap,
             kernel_directions=k,unit_pivots=pivots,residual_rows=left,proximity_objective=near,
             events=events,guard_coefficients=guards,weights=[1]*len(guards))
    if best is not None:
        out['records']=[dict(row,coefficients=best,integer_maxQ=max(map(abs,best)),
                             preservation='raw-only integral nullspace, guarded refit')]
    return out


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('packet','source','guards','output'):
        parser.add_argument(name,type=Path)
    parser.add_argument('--cap',type=int,choices=range(1,82),default=56)
    parser.add_argument('--seconds',type=int,choices=range(1,91),default=40)
    parser.add_argument('--near',action='store_true')
    parser.add_argument('--reuse-cuts',type=Path)
    a=parser.parse_args()
    if a.output.exists():
        parser.error('fresh receipt required')
    prior=json.loads(a.reuse_cuts.read_bytes()) if a.reuse_cuts else None
    out=search(*(json.loads(p.read_bytes()) for p in (a.packet,a.source,a.guards)),a.cap,a.seconds,
               near=a.near,prior=prior)
    atomic_json(a.output,out)
    print({k:v for k,v in out.items() if k not in ('guard_coefficients','records','events')},
          'rounds:',len(out['events']),flush=True)

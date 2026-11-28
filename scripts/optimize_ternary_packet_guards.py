"""Bounded-width exact oracle and integer guard refit for the ternary packet."""

import argparse
from dataclasses import dataclass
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

from compiler.ternary_shifted_series import _program
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from scripts.compile_ternary_joint_window import lift_complement, select_packet
from scripts.check_ternary_packet_uniform_guard import evaluate
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_joint_ternary_sum_guides import WINDOW, borrowed_ports


INF=1<<57


def native_guards():
    """Individual atom polynomials in the sign-plus packet coordinates."""
    _,atoms,trits,_,_=_program(11,3)
    raw=(*(p for i in sum(WINDOW,()) for p in trits[i]),
         *(v for _,_,ports in borrowed_ports() for v in ports if v is not None))
    return sign_plus_guards(atoms,raw)


def sign_plus_guards(atoms,raw):
    """Express the host's retained local atoms in packet axis order."""
    d=len(raw)+8; pos={v:i for i,v in enumerate(raw)}
    return tuple(restrict_coefficients(q,tuple((None,b+s,0) if v==0 else (pos[v],b,s)
                                              for v,b,s in aliases),d)
                 for q,aliases in atoms if all(v==0 or v in pos for v,_,_ in aliases))


def replay_guard_plan(packet, atoms, raw, certificate):
    """Match atom polynomials, not host positions, and reprove the two floors."""
    plans={}
    for g,w in zip(certificate['guard_coefficients'],certificate['weights'],strict=True):
        if type(w) is not int or w<1:
            raise ValueError('guard must retain its original unit penalty')
        plans.setdefault(tuple(g),[]).append(w)
    guards=sign_plus_guards(atoms,raw)
    weights=[]
    for g in guards:
        if not plans.get(tuple(g)):
            raise ValueError('guard certificate has no matching native atom')
        weights.append(plans[tuple(g)].pop())
    if any(plans.values()):
        raise ValueError('guard certificate contains unmatched native atoms')
    oracle=GuardOracle(packet,guards,len(raw)+8)
    good,bad=oracle.minimum(weights)
    if good is None or good['energy']!=0 or bad is None or bad['energy']<1:
        raise ValueError('replayed guard plan failed the unit gap')
    return weights,dict(elimination_width=oracle.width,on_promise_minimum=good,
                        off_promise_minimum=bad)


def scope(q,d):
    _,h,j=_zero_auxiliary_terms(q,d)
    return tuple(sorted({i for i,a in enumerate(h) if a}|{i for edge,w in j.items() if w for i in edge}))


@dataclass
class Factor:
    scope: tuple
    value: np.ndarray  # leading axis: no bad input / at least one bad input
    word: np.ndarray   # bitmask containing only eliminated variables


def factor(s,valid,bad=INF):
    v=np.broadcast_arrays(np.asarray(valid,dtype=np.int64),np.asarray(bad,dtype=np.int64))
    out=np.stack(v).reshape((2,)+(2,)*len(s))
    return Factor(tuple(s),out,np.zeros(out.shape,dtype=np.uint64))


def min_fill(scopes,d):
    active={i:set() for i in range(d)}
    for s in scopes:
        v=set(s)
        for i in s:
            active[i].update(v-{i})
    order=[];peak=0
    while active:
        i=min(active,key=lambda x:(sum(b not in active[a] for a,b in combinations(sorted(active[x]),2)),
                                   len(active[x]),x))
        side=active.pop(i);peak=max(peak,len(side));order.append(i)
        for j in side:
            active[j]=(active[j]|side)-{i,j}
    return tuple(order),peak


def join(a,b):
    s=tuple(sorted(set(a.scope)|set(b.scope)))
    def extend(x):
        shape=(2,)+tuple(2 if k in x.scope else 1 for k in s)
        return x.value.reshape(shape),x.word.reshape(shape)
    av,aw=extend(a);bv,bw=extend(b)
    def add(i,j):
        return np.where((av[i]>=INF)|(bv[j]>=INF),INF,av[i]+bv[j]), aw[i]|bw[j]
    v0,w0=add(0,0);v1,w1=add(1,0)
    for i,j in ((0,1),(1,1)):
        p,w=add(i,j); better=p<v1
        w1=np.where(better,w,w1);v1=np.minimum(v1,p)
    return Factor(s,np.stack((v0,v1)),np.stack((w0,w1)))


def eliminate(f,i):
    axis=f.scope.index(i)+1
    v,w=f.value,f.word
    v0=np.take(v,0,axis);v1=np.take(v,1,axis)
    w0=np.take(w,0,axis);w1=np.take(w,1,axis)|np.uint64(1<<i)
    return Factor(tuple(k for k in f.scope if k!=i),np.minimum(v0,v1),np.where(v1<v0,w1,w0))


class GuardOracle:
    def __init__(self,packet,guards,d,max_width=18):
        if not 1<=d<=63:
            raise ValueError('bounded integer witness requires at most 63 coordinates')
        if any(type(a) is not int for q in (packet,*guards) for a in q):
            raise ValueError('exact oracle requires literal integer coefficients')
        self.q=packet;self.guards=guards;self.d=d
        if sum(map(abs,packet))+sum(sum(map(abs,g)) for g in guards)>=INF//4:
            raise ValueError('polynomial coefficient size exceeds exact sentinel range')
        c,h,j=_zero_auxiliary_terms(packet,d)
        self.static=[factor((),c)]
        self.static.extend(factor((i,),(0,a)) for i,a in enumerate(h) if a)
        self.static.extend(factor((i,j),((0,0),(0,w))) for (i,j),w in j.items() if w)
        self.guard_tables=[]
        for g in guards:
            s=scope(g,d)
            if len(s)>8:
                raise ValueError('promise factor scope exceeded the local limit')
            table=[]
            for word in range(1<<len(s)):
                bit=[0]*d
                for k,i in enumerate(s):
                    bit[i]=(word>>(len(s)-1-k))&1
                table.append(evaluate(g,bit))
            if min(table)<0 or min(table)!=0:
                raise ValueError('guard table is not a nonnegative normalized penalty')
            self.guard_tables.append((s,np.asarray(table,dtype=np.int64)))
        self.order,self.width=min_fill([f.scope for f in self.static]+[s for s,_ in self.guard_tables],d)
        if self.width>max_width:
            raise ValueError(f'exact elimination width {self.width} exceeds configured limit')

    def minimum(self,weights):
        if len(weights)!=len(self.guard_tables) or any(type(w) is not int or w<0 for w in weights):
            raise ValueError('one nonnegative integer charge per guard required')
        if sum(map(abs,self.q))+sum(w*int(g.max()) for w,(_,g) in zip(weights,self.guard_tables))>=INF//4:
            raise ValueError('integer energy might exceed the exact sentinel range')
        factors=self.static+[factor(s,np.where(g==0,0,INF),np.where(g!=0,w*g,INF))
                             for (s,g),w in zip(self.guard_tables,weights,strict=True)]
        for i in self.order:
            bucket=[f for f in factors if i in f.scope]
            if not bucket:
                continue
            factors=[f for f in factors if i not in f.scope]
            f=bucket[0]
            for nxt in bucket[1:]:
                f=join(f,nxt)
            factors.append(eliminate(f,i))
        f=factors[0]
        for nxt in factors[1:]:
            f=join(f,nxt)
        out=[]
        for bad in (0,1):
            if f.value[bad]>=INF:
                out.append(None)
                continue
            word=int(f.word[bad]);bits=tuple(word>>i&1 for i in range(self.d))
            raw=int(evaluate(self.q,bits));g=[int(evaluate(u,bits)) for u in self.guards]
            e=raw+sum(w*v for w,v in zip(weights,g,strict=True))
            if e!=f.value[bad] or bool(any(g))!=bool(bad):
                raise ValueError('elimination witness did not replay')
            out.append(dict(energy=e,word=word,raw_energy=raw,guard_energies=g))
        return tuple(out)


def bond_rows(packet,guards,d):
    v=[lift_complement(x,d)[d+1:-1] for x in (packet,*guards)]
    # Coefficients here are literal binary couplers, not Ising couplers.
    mat=np.asarray(v,dtype=np.int64).T
    return mat[np.any(mat,axis=1)]


def guard_master(bonds,cuts,upper,seconds):
    g=len(upper)
    A=np.r_[np.c_[bonds[:,1:],np.full(len(bonds),-1)],
            np.c_[-bonds[:,1:],np.full(len(bonds),-1)],
            np.asarray([[-v for v in row]+[0] for row in cuts],dtype=np.int64).reshape(-1,g+1)]
    b=np.r_[-bonds[:,0],bonds[:,0],[-req for req in cuts.values()]]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        fit=milp(np.r_[np.ones(g),1+sum(upper)],integrality=np.ones(g+1),
                 bounds=Bounds(np.r_[np.ones(g),0],np.r_[upper,np.inf]),
                 constraints=LinearConstraint(A,-np.inf,b),options={'threads':1,'time_limit':seconds})
    if fit.x is None:
        return None,int(fit.status)
    result=np.rint(fit.x).astype(np.int64)
    if np.any(A@result>b) or any(not 1<=int(x)<=u for x,u in zip(result[:-1],upper,strict=True)):
        raise ValueError('integer master returned an invalid candidate')
    return result.tolist(),int(fit.status)


def optimize(packet,guards,upper,seconds,limit):
    d=42
    oracle=GuardOracle(packet,guards,d)
    good,bad=oracle.minimum(upper)
    if good is None or good['energy']!=0 or bad is None or bad['energy']<1:
        raise ValueError('starting exact guard certificate did not replay')
    bonds=bond_rows(packet,guards,d)
    peak=lambda w:int(np.abs(bonds[:,0]+bonds[:,1:]@w).max())
    cuts={};events=[]
    def learn(bad):
        ind=tuple(bad['guard_energies']);rhs=1-bad['raw_energy']
        fresh=cuts.get(ind,0)<rhs
        cuts[ind]=max(rhs,cuts.get(ind,0))
        return fresh
    lo,hi=0,max(upper)
    while hi-lo>1:
        mid=(hi+lo)//2
        _,bad=oracle.minimum([mid]*len(upper))
        if bad['energy']>=1:
            hi=mid
        else:
            lo=mid
            learn(bad)
    _,uniform_bad=oracle.minimum([hi]*len(upper))
    best=[hi]*len(upper)
    deadline=time.monotonic()+seconds
    for i in range(limit):
        remaining=deadline-time.monotonic()
        if remaining<.2:
            break
        solution,status=guard_master(bonds,cuts,upper,min(3.,remaining))
        row=dict(iteration=i,cut_rows=len(cuts),milp_status=status)
        events.append(row)
        if solution is None:
            break
        w=solution[:-1]
        good,bad=oracle.minimum(w)
        row.update(weights=w,binary_pair_peak=peak(w),off_promise_minimum=bad)
        if good is None or good['energy']!=0 or bad is None:
            raise ValueError('guard domain lost a required branch')
        if bad['energy']>=1:
            best=w
            break
        if not learn(bad):
            raise ValueError('separation returned a previously enforced constraint')
    good,bad=oracle.minimum(best)
    return dict(status='exact_guard_viable',guard_coefficients=guards,weights=best,
                exact_on_promise_minimum=good,exact_off_promise_minimum=bad,
                width=oracle.width,order=oracle.order,starting_binary_pair_peak=peak(upper),
                minimum_uniform_weight=hi,uniform_binary_pair_peak=peak([hi]*len(upper)),
                uniform_off_promise_minimum=uniform_bad,
                binary_pair_peak=peak(best),strict_unit_floor=bad['energy']>=1,
                guard_input_dim=d,events=events)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('packet','source','starting_leaf','output'):
        p.add_argument(name,type=Path)
    p.add_argument('--seconds',type=int,choices=range(1,91),default=45)
    p.add_argument('--limit',type=int,choices=range(1,601),default=220)
    a=p.parse_args()
    if a.output.exists():
        p.error('fresh receipt required')
    source,q0,old=map(lambda x:json.loads(x.read_bytes()),(a.source,a.packet,a.starting_leaf))
    q,*_=select_packet(q0,source)
    if q['unit_gap_numerator']!=1 or old['gap']!=1:
        p.error('unit-gap source required')
    guards=native_guards()
    # The saved host orders its atoms differently from the source packet.
    # A uniform envelope dominates its entire multiset without using that order.
    report=optimize(q['coefficients'],guards,[1+max(old['repaired_raw_only_guards'])]*len(guards),
                    a.seconds,a.limit)
    atomic_json(a.output,report)
    print({k:v for k,v in report.items() if k not in ('guard_coefficients','events')},flush=True)
    print('Benders rounds:',len(report['events']),flush=True)

"""Synthesize small quadratic banks between two literal weight readouts."""

import argparse
from fractions import Fraction
from itertools import combinations, product
import json
import math
from pathlib import Path
import sys
import time
import warnings

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csr_matrix, eye, hstack, vstack

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.modular_boolean_dictionary import nullspace_mod_prime
from compiler.prime_square_parent_lift import PARENT_FIELDS, _parent_chart, _nonzero_direction
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json


def bitrows(n):
    return ((np.arange(1<<n,dtype=np.int64)[:,None]>>np.arange(n))&1).astype(np.int8)


class Cell:
    def __init__(self,inputs,outputs,roots=None):
        self.inputs=inputs; self.outputs=outputs
        self.n=n=inputs+outputs
        self.offset=None
        if roots is None:
            B=bitrows(n)
        else:
            roots=tuple(sorted(set(roots)))
            self.offset={root:i*(1<<outputs) for i,root in enumerate(roots)}
            words=np.array(roots)[:,None]|(np.arange(1<<outputs)<<inputs)
            B=((words.flatten()[:,None]>>np.arange(n))&1).astype(np.int8)
        i,j=np.array(list(combinations(range(n),2))).T
        self.F=csr_matrix(np.c_[B,B[:,i]*B[:,j],np.ones(len(B),dtype=np.int8)])
        self.k=self.F.shape[1]
        I=eye(self.k,format='csr'); cone=csr_matrix(-np.ones((self.k,1)))
        self.cap=vstack((hstack((I,cone)),hstack((-I,cone))),format='csr')

    def bounds(self,care):
        lb=np.zeros(self.F.shape[0],dtype=np.int64); zeros=[]
        for root,valid in care.items():
            for z in range(1<<self.outputs):
                ix=(root|(z<<self.inputs)) if self.offset is None else self.offset[root]+z
                if z in valid:
                    zeros.append(ix)
                else:
                    lb[ix]=1
        return lb,np.asarray(sorted(zeros))

    def fit(self,care,seconds=1.5,integer=False,cap=64):
        b,zeros=self.bounds(care)
        F=self.F;k=self.k
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            res=linprog(np.r_[np.zeros(k),1],
                A_ub=vstack((hstack((-F,csr_matrix((len(b),1)))),self.cap)), b_ub=np.r_[-b,np.zeros(2*k)],
                A_eq=hstack((F[zeros],csr_matrix((len(zeros),1)))),b_eq=np.zeros(len(zeros)),
                bounds=[(None,None)]*k+[(0,None)],method='highs',options={'threads':1,'time_limit':seconds})
        event=dict(lp_status=int(res.status))
        if not res.success:
            return event
        event['relaxation_peak']=float(res.fun)
        fr=[Fraction(float(v)).limit_denominator(2048) for v in res.x[:k]]
        denom=math.lcm(*(v.denominator for v in fr))
        q=[int(v*denom) for v in fr]
        if sum(map(abs,q))*denom<1<<49:
            E=F@np.asarray(q,dtype=np.int64)
            if np.all(E>=denom*b) and np.all(E[zeros]==0):
                event['rational_proof']=dict(coefficients=q,gap=denom,peak=max(map(abs,q)))
                if max(map(abs,q))<=cap and denom==1:
                    event['integer_proof']=q
                    return event
        if not integer:
            return event
        # A distinct integer optimum need not be obtained by rounding the LP.
        h=np.full(len(b),np.inf); h[zeros]=0
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            res=milp(np.r_[np.zeros(k),1],integrality=np.ones(k+1),
                bounds=Bounds(np.r_[np.full(k,-cap),0], np.full(k+1,cap)),
                constraints=[LinearConstraint(hstack((F,csr_matrix((len(b),1)))),b,h),
                             LinearConstraint(self.cap,-np.inf,0)],
                options={'threads':1,'time_limit':seconds})
        event['integer_status']=int(res.status)
        if res.x is not None:
            q=np.rint(res.x[:k]).astype(np.int64); E=F@q
            if np.any(E<b) or np.any(E[zeros]) or np.max(np.abs(q))>cap:
                raise ValueError('integer cell did not pass full-cube replay')
            event['integer_proof']=q.tolist()
        return event


def transition_pairs(coords,choices,p):
    """For coordinate i use (literal input index, complemented) or a constant."""
    out=[]
    for i,(a,b) in enumerate(zip(coords,choices,strict=True)):
        if a==0:
            out.append(((-1,0),(i,0)) if not b else ((i,1),(-1,1)))
        elif a==1:
            out.append(((-1,0),(i,1)) if not b else ((i,0),(-1,1)))
        elif a==(p+1)//2:
            out.append(((i,0),(i,1)))
        else:
            raise ValueError('unrecognized literal anchor coordinate')
    return out


def encode_literal(word,lit):
    i,c=lit
    return c if i<0 else ((word>>i)&1)^c


def allowed_transitions(roots,ports):
    return {w: {sum(encode_literal(w,a[i])<<j for j,a in enumerate(ports)) for i in (0,1)} for w in roots}


def fit_half(record,raw,seconds,*,wide=False):
    parent={k:raw[k] for k in PARENT_FIELDS}
    p,d,z,rows,l,r,x,y=_parent_chart(parent,None)
    if inverse_leaf_fingerprint(parent)!=record['parent'] or list(z)!=record['root_words']:
        raise ValueError('pinned parent changed')
    f=record['feature']; cols=record['support']
    R=np.c_[rows,f][:,[0,*(i+1 for i in cols)]]
    s=len(cols); k=s+1
    F=Cell(d,1)
    gate=F.fit({w:{b} for w,b in zip(z,f,strict=True)},seconds=7,integer=True,cap=32)
    # Search every half/Boolean anchor for the same arithmetic feature.
    base=nullspace_mod_prime(np.c_[-y[:,None]*R,x[:,None]*R],p)
    roots=tuple({sum(int(b)<<i for i,b in enumerate(row[1:])) for row in R})
    full_roots=tuple(w|(b<<d) for w,b in zip(z,f,strict=True))
    B=Cell(d+1,s,full_roots) if wide else Cell(s,s)
    deadline=time.monotonic()+seconds
    events=[]; anchors=0; tested=set(); candidate=None
    for h in product((0,1,(p+1)//2),repeat=s):
        if time.monotonic()>=deadline:
            break
        a=np.array((1,*h))
        ker=nullspace_mod_prime(np.stack((base[:,:k]@a,base[:,k:]@a)),p)@base%p
        q=_nonzero_direction(R,ker,p)
        if q is None:
            continue
        anchors+=1
        variable=[j for j,u in enumerate(h) if u in (0,1)]
        for choices in product((0,1),repeat=len(variable)):
            if time.monotonic()>=deadline:
                break
            mask=[0]*s
            for j,b in zip(variable,choices,strict=True):
                mask[j]=b
            ports=transition_pairs(h,mask,p)
            if wide:
                mapped=tuple(tuple((cols[i],c) if i>=0 else (i,c) for i,c in pair) for pair in ports)
                care=allowed_transitions(full_roots,mapped)
            else:
                care=allowed_transitions(roots,ports)
            tag=tuple((w,*sorted(v)) for w,v in sorted(care.items()))
            if tag in tested:
                continue
            tested.add(tag)
            ev=B.fit(care,integer=True,cap=32)
            events.append(dict(anchor=h,modes=mask,margins={key:v for key,v in ev.items() if not key.endswith('_proof')}))
            if ev.get('integer_proof') or (ev.get('rational_proof') and candidate is None):
                candidate=dict(anchor=h,modes=mask,ports=ports,direction=q.tolist(),bank=ev,
                               all_root_inputs=wide)
            if ev.get('integer_proof'):
                break
        if candidate is not None and candidate['bank'].get('integer_proof'):
            break
    return dict(prime=p,parent_in=parent,feature=f,cols=cols,gate=gate,anchors_checked=anchors,
                tests=events,candidate=candidate,deadline_reached=time.monotonic()>=deadline)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('arith',type=Path);parser.add_argument('output',type=Path)
    parser.add_argument('--seconds',type=int,choices=range(1,91),default=45)
    parser.add_argument('--wide',action='store_true',help='fit on the complete parent chart, allowing off-chart negative costs')
    a=parser.parse_args()
    if a.output.exists():
        parser.error('fresh receipt required')
    rows=json.loads(a.arith.read_bytes())['records']
    out=[]
    for row in rows:
        if row['status']!='anchored_arithmetic_candidate':
            continue
        proof=fit_half(row,compile_shared_inverse_leaf(row['prime']),a.seconds,wide=a.wide)
        out.append(proof);atomic_json(a.output,dict(records=out))
        print(row['prime'],'feature LP',proof['gate']['lp_status'],'feature integer',
              bool(proof['gate'].get('integer_proof')),'anchors',proof['anchors_checked'],
              'banks',len(proof['tests']),'found',bool(proof['candidate']),flush=True)

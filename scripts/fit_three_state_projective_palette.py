"""Jointly choose the nonzero zero-energy outputs of a projective bank."""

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
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import coo_matrix, csr_matrix, eye, hstack, vstack

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.prime_square_parent_lift import PARENT_FIELDS,_parent_chart
from sat_qubo.modular_cache import _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json


def choices_for(pairs,complement,allones):
    if complement:
        return tuple((tuple(a),tuple(z^allones for z in a)) for a in pairs if a[0]^a[1]!=allones)
    return tuple((tuple(a),tuple(b)) for a in pairs for b in pairs if not set(a)&set(b))


def geometry(chart,meta,row):
    p,d,words,raw,*_=_parent_chart(chart,None)
    if meta['parent']!=inverse_leaf_fingerprint(chart) or tuple(meta['root_words'])!=tuple(words):
        raise ValueError('palette does not correspond to the pinned parent')
    s=meta['bank_width']; n=1<<s; comp=meta['complement']; z=np.arange(n,dtype=np.int64)
    dig=(z[:,None]>>np.arange(s))&1
    weights=np.asarray(row['weights'],dtype=np.int64); AB=dig@weights%p
    slopes=meta['root_slopes']; root=np.asarray(raw[:,1:]); total=len(words)
    pairings=list(combinations(range(s),2)); k=s+d*s+len(pairings)
    pi,pj=np.asarray(pairings).T
    F=csr_matrix(np.c_[np.tile(dig,(total,1)),(root[:,:,None,None]*dig.T[None,None,:,:])
                       .transpose(0,3,1,2).reshape(total*n,d*s),np.tile(dig[:,pi]*dig[:,pj],(total,1))])
    allowed=(AB[:,1][None,:]-np.asarray(slopes)[:,None]*AB[:,0])%p==0
    groups=[]; ix={w:i for i,w in enumerate(words)}
    for i,w in enumerate(words):
        j=ix[w^((1<<d)-1)]
        if j>i:
            if slopes[i]!=slopes[j]:
                raise ValueError('parent complement must preserve projective slope')
            groups.append((i,j,choices_for(row['slope_pairs'][str(slopes[i])],comp,n-1)))
    if any(not a for _,_,a in groups):
        raise ValueError('palette lacks disjoint choices on a slope')
    return p,d,s,n,comp,AB,F,allowed,groups,pairings


def fit(chart,meta,row,cap,seconds):
    p,d,s,n,comp,AB,F,allowed,groups,pairings=geometry(chart,meta,row)
    k=F.shape[1];total=len(allowed)
    options=sum(len(a) for _,_,a in groups)
    select={};eq_rows=[];eq_cols=[];at=0
    for g,(i,j,opts) in enumerate(groups):
        for a,b in opts:
            eq_rows.append(g);eq_cols.append(at)
            for r,zs in ((i,a),(j,b)):
                for w in zs:
                    select.setdefault(r*n+w,[]).append(at)
            at+=1
    selected=sorted(select)
    rr=[];cc=[];vv=[];rhs=[]
    for i,idx in enumerate(selected):
        M=cap*int(F[idx].sum())
        for w in select[idx]:
            rr.append(i);cc.append(w);vv.append(M)
        rhs.append(M)
    head=coo_matrix((vv,(rr,cc)),shape=(len(selected),options)).tocsr()
    E=hstack((csr_matrix((len(groups),k+1)),coo_matrix((np.ones(options),(eq_rows,eq_cols)),
                                                       shape=(len(groups),options))),format='csr')
    row_cap=vstack((hstack((eye(k),-np.ones((k,1)))),hstack((-eye(k),-np.ones((k,1))))),format='csr')
    constr=[LinearConstraint(hstack((F,csr_matrix((total*n,options+1)))),~allowed.flatten(),np.inf),
            LinearConstraint(hstack((F[selected],csr_matrix((len(selected),1)),head)),-np.inf,rhs),
            LinearConstraint(E,1,1),
            LinearConstraint(hstack((row_cap,csr_matrix((2*k,options)))),-np.inf,0)]
    if comp:
        # Q(1-r,1-z)=Q(r,z). The zero baseline also requires
        # each root-to-bank coupling row to sum to zero.
        A=np.zeros((d+s,k+options+1),dtype=np.int64)
        for i in range(d):
            A[i,s+i*s:s+(i+1)*s]=1
        for j in range(s):
            A[d+j,j]=2
            A[d+j,s+j:s+d*s:s]=1
        for b,(i,j) in enumerate(pairings,s+d*s):
            A[d+i,b]=A[d+j,b]=1
        constr.append(LinearConstraint(csr_matrix(A),0,0))
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        sol=milp(np.r_[np.zeros(k),1.,np.zeros(options)],integrality=np.ones(k+options+1),
                 bounds=Bounds(np.r_[np.full(k,-cap),np.zeros(1+options)],
                               np.r_[np.full(k+1,cap),np.ones(options)]),constraints=constr,
                 options={'threads':1,'time_limit':seconds})
    out=dict(status=int(sol.status),choices=options,cut_rows=total*n+len(selected),
             message=str(sol.message))
    if sol.x is None:
        return out
    q=np.rint(sol.x[:k]).astype(np.int64)
    e=(F@q).reshape(total,n)
    if np.any(e<~allowed) or np.any(e[:,0]) or max(map(abs,q),default=0)>cap:
        raise ValueError('candidate energy or cap failed integer replay')
    zeros=[np.flatnonzero(x==0).tolist() for x in e]
    for i,js in enumerate(zeros):
        can={0}
        for r in meta['radix_digits']:
            can={(a+r*int(AB[j,0]))%p for a in can for j in js}
        if len(can)!=p:
            raise ValueError(f'missing high residue at pinned root {i}')
    pairs={(i,d+j):int(q[s+i*s+j]) for i in range(d) for j in range(s)}
    pairs.update({(d+i,d+j):int(q[b]) for b,(i,j) in enumerate(pairings,s+d*s)})
    coeff=_zero_auxiliary_vector(0,[0]*d+q[:s].tolist(),pairs)
    return dict(out,proof=coeff,zero_words=zeros,weights=row['weights'],peak=max(map(abs,coeff)))


def search_faces(chart,meta,row,seconds,limit=100):
    """Try real feasibility first along a bounded tree of zero-set choices."""
    p,d,s,n,comp,AB,F,allowed,groups,pairings=geometry(chart,meta,row)
    k=F.shape[1]
    group_defs=[]
    for i,j,opts in groups:
        group_defs.append(tuple(tuple(sorted((i*n+a,i*n+b,j*n+c,j*n+v)))
                                for (a,b),(c,v) in opts))
    group_defs.sort(key=len)
    if comp:
        root_rows=np.arange(len(allowed)*n).reshape(-1,n)[:len(groups)].flatten()
        # _parent_chart emits sorted root words, pairing row i with row −i−1.
        base=F[root_rows];floors=(~allowed.flatten())[root_rows]
        sym=np.zeros((d+s,k),dtype=np.int64)
        for i in range(d):
            sym[i,s+i*s:s+(i+1)*s]=1
        for j in range(s):
            sym[d+j,j]=2;sym[d+j,s+j:s+d*s:s]=1
        for b,(i,j) in enumerate(pairings,s+d*s):
            sym[d+i,b]=sym[d+j,b]=1
    else:
        base=F;floors=~allowed.flatten();sym=np.empty((0,k),dtype=np.int64)
    abs_sym=csr_matrix(sym);deadline=time.monotonic()+seconds
    stages=[];best=None;timed_out=False
    def search(level,support,coef):
        nonlocal best,timed_out
        if level==len(group_defs):
            best=coef
            return True
        opts=group_defs[level]
        if coef is not None:
            opts=sorted(opts,key=lambda q:max(abs(F[list(q)]@coef)))
        for z in opts:
            if len(stages)>=limit or deadline-time.monotonic()<.04:
                timed_out=True
                return False
            # Fix the prescribed zeros. Previous feasible coefficients can
            # satisfy a new block without another LP.
            add=(*support,*z)
            passed=coef is not None and np.max(np.abs(F[list(z)]@coef))<1e-8
            if not passed:
                eq=vstack((abs_sym,F[list(add)]),format='csr')
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    res=linprog(np.zeros(k),A_ub=-base,b_ub=-floors.astype(np.int8),A_eq=eq,
                                b_eq=np.zeros(eq.shape[0]),bounds=(None,None),method='highs',
                                options={'threads':1,'time_limit':min(2.,deadline-time.monotonic())})
                stages.append(dict(depth=level,words=z,status=int(res.status)))
                if not res.success:
                    timed_out |= res.status!=2
                    continue
                q=res.x
            else:
                q=coef
            if search(level+1,add,q):
                return True
        return False
    search(0,(),None)
    out=dict(status='timeout_or_cutoff' if timed_out and best is None else 'no_real_face_in_search_model',
             depths=[x['depth'] for x in stages],stages=stages)
    if best is None:
        return out
    w=[Fraction(float(v)).limit_denominator(4096) for v in best]
    norm=math.lcm(*(a.denominator for a in w))
    q=[int(a*norm) for a in w]
    if max(map(abs,q),default=0)*len(q)+norm>=1<<51:
        return dict(out,status='floating_face_unreconstructed')
    e=(F@np.asarray(q,dtype=np.int64)).reshape(allowed.shape)
    if np.any(e<norm*(~allowed)) or np.any(e[:,0]):
        return dict(out,status='floating_face_unreconstructed')
    zeros=[np.flatnonzero(x==0).tolist() for x in e]
    for i,js in enumerate(zeros):
        can={0}
        for r in meta['radix_digits']:
            can={(a+r*int(AB[j,0]))%p for a in can for j in js}
        if len(can)!=p:
            return dict(out,status='floating_face_unreconstructed')
    pairs={(i,d+j):q[s+i*s+j] for i in range(d) for j in range(s)}
    pairs.update({(d+i,d+j):q[b] for b,(i,j) in enumerate(pairings,s+d*s)})
    coeff=_zero_auxiliary_vector(0,[0]*d+q[:s],pairs)
    return dict(out,status='verified_care_face',gap=norm,proof=coeff,weights=row['weights'],
                zero_words=zeros,peak=max(map(abs,coeff)))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('palettes',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--count',type=int,choices=range(1,41),default=8)
    p.add_argument('--seconds',type=int,choices=range(1,21),default=3)
    p.add_argument('--cap',type=int,choices=range(2,65),default=16)
    p.add_argument('--face-search',action='store_true')
    a=p.parse_args()
    if a.output.exists():
        p.error('fresh receipt required')
    meta=json.loads(a.palettes.read_bytes()); raw=compile_shared_inverse_leaf(meta['prime'])
    chart={k:raw[k] for k in PARENT_FIELDS};history=[]
    for i,row in enumerate(meta['records'][:a.count]):
        r=search_faces(chart,meta,row,a.seconds) if a.face_search else fit(chart,meta,row,a.cap,a.seconds)
        history.append(dict(palette=i,**r))
        atomic_json(a.output,dict(parent=chart,metadata={k:v for k,v in meta.items() if k!='records'},records=history))
        print(i,{k:v for k,v in r.items() if k not in ('proof','zero_words','stages','depths')},
              'LP faces',len(r.get('stages',[])),flush=True)
        if 'proof' in r:
            break

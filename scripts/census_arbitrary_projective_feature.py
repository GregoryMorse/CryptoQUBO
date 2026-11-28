"""Exact finite-field screen of every one-bit root feature on a prime chart."""

import argparse
from itertools import combinations, product
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.modular_boolean_dictionary import nullspace_mod_prime, rref_mod_prime
from compiler.prime_square_parent_lift import PARENT_FIELDS, _lift_root_labels, _parent_chart
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json


def project(m,p):
    """Split exact Gaussian elimination into solution and consistency maps."""
    n,d=m.shape
    reduced,pivot=rref_mod_prime(np.column_stack((m,np.eye(n,dtype=np.int64))),p)
    rank=sum(i<d for i in pivot)
    left=reduced[rank:,d:]
    solution=np.zeros((d,n),dtype=np.int64)
    solution[pivot[:rank]]=reduced[:rank,d:]
    if np.any(left@m%p) or np.any((m@solution@m-m)%p):
        raise ValueError('projection did not replay')
    return left,solution


def binary_kernel(matrix,p,cubes,limit=17):
    """Enumerate exact 0/1 solutions given a small free-coordinate budget."""
    n=matrix.shape[1]
    r,piv=rref_mod_prime(matrix,p)
    free=tuple(i for i in range(n) if i not in piv)
    d=len(free)
    if d>limit:
        return None,d
    if d not in cubes:
        cubes[d]=((np.arange(1<<d,dtype=np.int32)[:,None]>>np.arange(d))&1).astype(np.int16)
    bits=cubes[d]
    q=(-r[:len(piv),free]%p).astype(np.int16)
    for i in sorted(range(len(piv)),key=lambda i:-np.count_nonzero(q[i])):
        z=(bits@q[i])%p
        bits=bits[z<=1]
        if not len(bits):
            break
    out=np.zeros((len(bits),n),dtype=np.int64)
    out[:,free]=bits
    out[:,piv]=(bits@q.T)%p
    if np.any(out@matrix.T%p) or np.any(out>1):
        raise ValueError('Boolean consistency enumeration failed')
    return out,d


def avoid_affine(start, slopes,p):
    """Choose a point in the coset that avoids all nonzero-root hyperplanes."""
    active=slopes.any(axis=1)
    if np.any(~active&(start==0)):
        return None
    last={int(i):int(np.flatnonzero(slopes[i])[-1]) for i in np.flatnonzero(active)}
    z=np.zeros(slopes.shape[1],dtype=np.int64)
    for j in range(len(z)):
        cannot={int(-start[i]-slopes[i,:j]@z[:j])*pow(int(slopes[i,j]),-1,p)%p
                for i,k in last.items() if j==k}
        z[j]=next(v for v in range(p) if v not in cannot)
    if np.any((start+slopes@z)%p==0):
        raise ValueError('affine hyperplane avoidance failed')
    return z


def anchor_candidate(R,ker,q,u,v,a,b,p,*,half_anchors=False):
    k=R.shape[1]
    x=(R@q[:k]+a*v)%p
    slopes=R@ker[:,:k].T%p
    alphabet=(0,1,(p+1)//2) if half_anchors else (0,1)
    for coords in product(alphabet,repeat=k):
        bit=coords[-1]
        row=np.array((1,*coords[:-1]))
        if [*row,bit] in u:
            continue
        bank=np.stack((ker[:,:k]@row,ker[:,k:]@row))%p
        need=-np.array((q[:k]@row+a*bit,q[k:]@row+b*bit))%p
        left,ext=project(bank,p)
        if np.any(left@need%p):
            continue
        z=(ext@need)%p
        sub=nullspace_mod_prime(bank,p)
        move=avoid_affine((x+slopes@z)%p,slopes@sub.T%p,p)
        if move is not None:
            coef=(q+(z+move@sub)@ker)%p
            return coords,np.r_[coef[:k],a,coef[k:],b].tolist()
    return None


def scan(raw,seconds,extra=0,half_anchors=False):
    parent={k:raw[k] for k in PARENT_FIELDS}
    p,d,words,rows,l,r,x,y=_parent_chart(parent,None)
    _lift_root_labels(p,rows,l,r,x,y)
    budget=4*(p*p-1).bit_length()+extra
    support=(budget-(d+1))//(p-1).bit_length()
    results=dict(prime=p,parent=inverse_leaf_fingerprint(parent),maximum_support=support,
                 support_ratio_cases=0,exhausted_cases=0,oversized_cases=0,maximum_free=0,
                 boolean_tables=0,nonvanishing_tables=0,root_width=d+1,budget=budget,
                 half_anchors=half_anchors)
    deadline=time.monotonic()+seconds
    cubes={}
    for cols in (c for s in range(support) for c in combinations(range(d),s)):
        R=rows[:,[0,*(j+1 for j in cols)]]
        k=R.shape[1]
        m=np.column_stack((-y[:,None]*R,x[:,None]*R))
        left,solve=project(m,p); ker=nullspace_mod_prime(m,p)
        forced=~(R@ker[:,:k].T%p).any(axis=1)
        for a,b in (*((1,b) for b in range(p)),(0,1)):
            if time.monotonic()>deadline:
                return dict(results,status='unresolved_timeout')
            results['support_ratio_cases']+=1
            D=(x*b-y*a)%p
            # v and (1-v) are equivalent by shifting each affine offset.
            norm=np.zeros((1,len(x)),dtype=np.int64); norm[0,0]=1
            v,free=binary_kernel(np.r_[left*D%p,norm],p,cubes)
            results['maximum_free']=max(results['maximum_free'],free)
            if v is None:
                results['oversized_cases']+=1
                continue
            results['exhausted_cases']+=1
            q=-(v*D)@solve.T%p
            av=(q[:,:k]@R[forced].T+a*v[:,forced])%p
            results['boolean_tables']+=len(v)
            keep=np.all(av!=0,axis=1)
            for update,values in zip(q[keep],v[keep],strict=True):
                results['nonvanishing_tables']+=1
                if 'first_unanchored' not in results:
                    choice=avoid_affine((R@update[:k]+a*values)%p,R@ker[:,:k].T%p,p)
                    coeff=(update+choice@ker)%p
                    results['first_unanchored']=dict(support=(*cols,d),feature=values.tolist(),
                        root_words=words,direction=np.r_[coeff[:k],a,coeff[k:],b].tolist())
                found=anchor_candidate(R,ker,update,np.c_[R,values].tolist(),values,a,b,p,
                                       half_anchors=half_anchors)
                if found is not None:
                    anchor,coef=found
                    P=np.c_[R,values]; z=len(coef)//2; A=P@coef[:z]%p; B=P@coef[z:]%p
                    if np.any(A==0) or np.any((x*B-y*A)%p):
                        raise ValueError('candidate affine identity failed')
                    return dict(results,status='anchored_arithmetic_candidate',support=(*cols,d),
                                feature=values.tolist(),root_words=words,anchor=anchor,direction=coef)
    return dict(results,status='exact_no_anchor' if not results['oversized_cases'] else 'unresolved_free_cap')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    parser.add_argument('--primes',nargs='+',type=int,default=(29,31))
    parser.add_argument('--seconds',type=int,choices=range(1,91),default=45)
    parser.add_argument('--extra',type=int,choices=range(0,6),default=0)
    parser.add_argument('--half-anchors',action='store_true')
    a=parser.parse_args()
    if a.output.exists():
        parser.error('fresh receipt required')
    receipts=[]
    for p in a.primes:
        row=scan(compile_shared_inverse_leaf(p),a.seconds,a.extra,a.half_anchors)
        print({k:v for k,v in row.items() if k!='first_unanchored'},flush=True);receipts.append(row)
        atomic_json(a.output,dict(records=receipts))

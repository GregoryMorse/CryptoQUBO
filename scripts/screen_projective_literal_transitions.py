"""Pack paired projective controls into literal-transition digit-bank ports."""

import argparse
from itertools import product
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.modular_boolean_dictionary import nullspace_mod_prime
from compiler.prime_square_parent_lift import PARENT_FIELDS, _lift_root_labels, _parent_chart
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json


def projective_batches(dim,p,chunk=16384):
    """Normalize the first nonzero coordinate to 1; visit every line once."""
    for pivot in range(dim-1,-1,-1):
        size=dim-pivot-1
        for start in range(0,p**size,chunk):
            a=np.arange(start,min(start+chunk,p**size),dtype=np.int64)
            row=np.zeros((len(a),dim),dtype=np.int64);row[:,pivot]=1
            row[:,pivot+1:]=a[:,None]//p**np.arange(size)%p
            yield row


def pack_counts(C,p):
    """Minimum ports for the nonconstant part with disjoint literal pairs."""
    code=np.minimum(C[:,:,0]*p+C[:,:,1],((-C[:,:,0])%p)*p+(-C[:,:,1])%p)
    out=np.zeros(len(C),dtype=np.int64)
    for j in range(code.shape[1]):
        same=(code[:,:j]==code[:,j,None]).sum(axis=1)
        out+=(code[:,j]!=0)&((same%2)==0)
    return out


def pack_one(D,p,width):
    """Construct port triples (branch zero literal, branch one literal, weight pair)."""
    d=len(D)-1
    nonzero=tuple(i for i in range(d) if D[i+1].any())
    def split(todo,slots):
        if not todo:
            yield (),()
            return
        if slots<0 or (len(todo)+1)//2>slots:
            return
        i,*rest=todo; C=D[i+1]
        for j in rest:
            if np.all(D[j+1]==((-C)%p)):
                port=((j,0),(i,0),C.tolist())
            elif np.all(D[j+1]==C):
                port=((j,1),(i,0),C.tolist())
            else:
                continue
            for paired,singles in split(tuple(k for k in rest if k!=j),slots-1):
                yield (port,*paired),singles
        for paired,singles in split(tuple(rest),slots-1):
            yield paired,(i,*singles)
    def literal(t):
        i,b=t
        v=np.zeros(d+1,dtype=np.int64); v[0]=b
        if i>=0:
            v[1+i]=1-2*b
        return v
    for paired,singles in split(nonzero,width):
        bias=sum((literal(z1)[0]-literal(z0)[0])*np.array(w) for z0,z1,w in paired)
        if len(paired)+len(singles)<width:
            # A free selector port can carry any leftover constant. Keep
            # simple AND-like single transitions in this representative.
            p0=(*paired,*(((-1,0),(i,0),D[i+1].tolist()) for i in singles))
            rem=(D[0]-bias)%p
            return p0 if not rem.any() else (*p0,((-1,0),(-1,1),rem.tolist()))
        choices=[(((-1,0),(i,0),D[i+1].tolist()),
                  ((-1,0),(i,1),((-D[i+1])%p).tolist()),
                  ((i,0),(i,1),((-D[i+1]*pow(2,-1,p))%p).tolist())) for i in singles]
        for ports in product(*choices):
            off=bias+sum((literal(z1)[0]-literal(z0)[0])*np.array(w) for z0,z1,w in ports)
            if not np.any((off-D[0])%p):
                return (*paired,*ports)
    return None


def screen(raw,seconds,max_results=40,augmentation=None):
    parent={k:raw[k] for k in PARENT_FIELDS}
    p,d,words,rows,l,r,x,y=_parent_chart(parent,None)
    _lift_root_labels(p,rows,l,r,x,y)
    if augmentation is not None:
        if inverse_leaf_fingerprint(parent)!=augmentation['parent'] or list(words)!=augmentation['root_words']:
            raise ValueError('projective augmentation changed the parent chart')
        rows=np.c_[rows,augmentation['feature']];d+=1
    width=(4*(p*p-1).bit_length()-d)//(p-1).bit_length()
    M=np.c_[-y[:,None]*rows,x[:,None]*rows]
    ker=nullspace_mod_prime(M,p)
    if len(ker)>6:
        return dict(prime=p,status='unresolved_dimension_limit',dimension=len(ker))
    counts=[]; total=0; packed=0; solutions=0; records=[]
    deadline=time.monotonic()+seconds
    for C in projective_batches(len(ker),p):
        if time.monotonic()>=deadline:
            break
        Q=(C@ker)%p
        A,B=Q[:,:d+1],Q[:,d+1:]
        idx=(A@rows.T%p!=0).all(axis=1)
        total+=len(Q)
        D=np.stack((A[idx],B[idx]),axis=2)
        cost=pack_counts(D[:,1:],p)
        hist=np.bincount(cost,minlength=d+1)
        counts=hist if not len(counts) else counts+hist
        for arr in D[cost<=width]:
            packed+=1
            ports=pack_one(arr,p,width)
            if ports is None:
                continue
            C=np.zeros_like(arr)
            for u,v,w in ports:
                for (i,flip),sign in ((u,-1),(v,1)):
                    C[0]+=sign*flip*np.asarray(w)
                    if i>=0:
                        C[i+1]+=sign*(1-2*flip)*np.asarray(w)
            if np.any((C-arr)%p):
                raise ValueError('compressed literal directions did not replay')
            solutions+=1
            if len(records)<max_results:
                records.append(dict(ports=ports,direction=arr.tolist()))
    expected=(p**len(ker)-1)//(p-1)
    return dict(prime=p,parent=inverse_leaf_fingerprint(parent),root_width=d,maximum_bank_width=width,
                projective_dimension=len(ker),visited=total,expected=expected,pack_count_histogram=list(map(int,counts)),
                low_port_count=packed,with_affine_offset=solutions,prototypes=records,
                root_words=words,status='exact_census' if expected==total else 'unresolved_timeout')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    parser.add_argument('--primes',nargs='+',type=int,default=(29,31))
    parser.add_argument('--seconds',type=int,choices=range(1,91),default=40)
    parser.add_argument('--feature-from',type=Path)
    a=parser.parse_args()
    if a.output.exists():
        parser.error('fresh receipt required')
    receipts=[]
    extra={} if a.feature_from is None else {r['prime']:r for r in json.loads(a.feature_from.read_bytes())['records']
                                          if r['status']=='anchored_arithmetic_candidate'}
    for p in a.primes:
        r=screen(compile_shared_inverse_leaf(p),a.seconds,augmentation=extra.get(p))
        receipts.append(r);atomic_json(a.output,dict(records=receipts))
        print({k:v for k,v in r.items() if k not in ('prototypes','root_words')},flush=True)

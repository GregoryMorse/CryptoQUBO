"""Try one certified AND/majority root feature before lifting a prime square."""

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

from compiler.anchored_prime_square import _directions
from compiler.modular_boolean_dictionary import nullspace_mod_prime
from compiler.prime_square_parent_lift import PARENT_FIELDS, _lift_root_labels, _parent_chart
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json


def features(rows):
    seen=set()
    for k,name in ((2,'and'),(3,'majority')):
        for axes in combinations(range(rows.shape[1]),k):
            for signs in product((0,1),repeat=k):
                args=rows[:,axes]^signs
                values=(args.sum(axis=1)>=2).astype(np.int64)
                identity=tuple(values^values[0])
                if len(set(identity))!=2 or identity in seen:
                    continue
                seen.add(identity)
                yield dict(name=name,axes=axes,complements=signs),values


def screen(raw, seconds):
    parent={k:raw[k] for k in PARENT_FIELDS}
    p,d,z,R,l,r,x,y=_parent_chart(parent,None)
    _lift_root_labels(p,R,l,r,x,y)
    limit=(4*(p*p-1).bit_length()-(d+1))//(p-1).bit_length()
    report=dict(prime=p,parent=inverse_leaf_fingerprint(parent),root_width=d+1,maximum_support=limit)
    tested=0; promising=0; residual_survivors=0; stop=time.monotonic()+seconds
    bank=list(features(R[:,1:]))
    vs=np.column_stack([v for _,v in bank])
    for cols in combinations(range(d),limit-1):
        R0=R[:,[0,*(i+1 for i in cols)]]
        base=np.column_stack((-y[:,None]*R0,x[:,None]*R0))
        left_kernel=nullspace_mod_prime(base.T,p)
        a=left_kernel@(-y[:,None]*vs)%p
        b=left_kernel@(x[:,None]*vs)%p
        if a.shape[0]:
            j=np.arange(a.shape[1]); k=(a!=0).argmax(axis=0)
            keep=np.flatnonzero(~(((a[k,j]*b-b[k,j]*a)%p)!=0).any(axis=0))
        else:
            keep=range(len(bank))
        tested+=len(bank)
        for index in keep:
            feature,v=bank[index]
            if time.monotonic()>=stop:
                return dict(report,status='budget_exhausted',tested=tested,projective_candidates=promising,
                            surviving_residual_tests=residual_survivors)
            residual_survivors+=1
            s=np.column_stack((R0,v))
            k=s.shape[1]
            A=np.column_stack((-y[:,None]*s,x[:,None]*s))
            ker=nullspace_mod_prime(A,p)
            if not len(ker) or not ((s@ker[:,:k].T)%p).any(axis=1).all():
                continue
            promising+=1
            found=next(_directions(s,x,y,p,range(1<<limit)),None)
            if found:
                anchor,row=found
                return dict(report,status='arithmetic_candidate',tested=tested,projective_candidates=promising,
                            feature=feature,support=(*cols,d),anchor=anchor,direction=row.tolist())
    return dict(report,status='no_direction_in_tested_feature_menu',tested=tested,projective_candidates=promising,
                surviving_residual_tests=residual_survivors)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    parser.add_argument('--primes',nargs='+',type=int,default=(29,31))
    parser.add_argument('--seconds',type=int,choices=range(1,91),default=32)
    a=parser.parse_args()
    if a.output.exists():
        parser.error('fresh receipt required')
    records=[]
    for p in a.primes:
        row=screen(compile_shared_inverse_leaf(p),a.seconds)
        records.append(row)
        atomic_json(a.output,dict(records=records))
        print(row,flush=True)

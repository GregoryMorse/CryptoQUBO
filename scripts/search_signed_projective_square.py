"""Find short projective banks on one member of each complemented root pair."""

import argparse
from itertools import combinations
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.anchored_prime_square import _directions
from compiler.prime_square_parent_lift import PARENT_FIELDS,_parent_chart,_lift_root_labels
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(p,max_s,seconds):
    raw=compile_shared_inverse_leaf(p)
    parent={k:raw[k] for k in PARENT_FIELDS}
    p,d,words,R,L,Y,x,y=_parent_chart(parent,None)
    inverse={w:(int(a),int(b)) for w,a,b in zip(words,x,y,strict=True)}
    for w,(a,b) in inverse.items():
        if inverse.get(w^((1<<d)-1))!=((-a)%p,(-b)%p):
            raise ValueError('this parent does not have signed complement symmetry')
    end=time.monotonic()+seconds;tabs=[];checked=0;curves=[];timeout=False
    for sign in range(d):
        axes=tuple(i for i in range(d) if i!=sign)
        select=R[:,sign+1]==0
        keep=[0,*(i+1 for i in axes)]
        r=R[select][:,keep];l=L[keep];t=Y[keep]
        _lift_root_labels(p,r,l,t,x[select],y[select])
        tabs.append((sign,axes,R[select],x[select],y[select]))
    for s in range(1,min(max_s,d-1)+1):
        for sign,axes,t,a,b in tabs:
            for cols in combinations(axes,s):
                if time.monotonic()>=end:
                    timeout=True;break
                sub=t[:,[0,*(j+1 for j in cols)]]
                checked+=1
                choices=_directions(sub,a,b,p,range(1<<s))
                for i,(anchor,row) in enumerate(choices):
                    curves.append(dict(sign=sign,active_columns=cols,anchor=anchor,projective_row=row.tolist()))
                    if i>=1:
                        break
            if timeout:
                break
        if curves or timeout:
            break
    return dict(prime=p,parent=inverse_leaf_fingerprint(parent),root_width=d,
                candidate_width=d+len(curves[0]['active_columns'])*(p-1).bit_length() if curves else None,
                support_cases=checked,exhausted=not timeout,records=curves)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--primes',nargs='+',type=int,default=(7,11,13,17,19,23,29,31))
    p.add_argument('--max-support',type=int,choices=range(1,9),default=7)
    p.add_argument('--seconds',type=int,choices=range(1,61),default=20)
    a=p.parse_args()
    if a.output.exists():
        p.error('fresh receipt required')
    results=[]
    for prime in a.primes:
        try:
            row=run(prime,a.max_support,a.seconds)
        except ValueError as exc:
            row=dict(prime=prime,unsupported=str(exc))
        results.append(row);atomic_json(a.output,dict(records=results))
        print({k:v for k,v in row.items() if k!='records'},'	choices',len(row.get('records',[])),flush=True)

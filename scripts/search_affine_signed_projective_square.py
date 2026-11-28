"""Screen sections with an eliminated bit on a signed odd-popcount layer."""

import argparse
from itertools import combinations
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.anchored_prime_square import _directions
from compiler.prime_square_parent_lift import PARENT_FIELDS, _lift_root_labels, _parent_chart
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json


def affine_sections(rows, arities):
    d = rows.shape[1]-1
    for k in arities:
        mid = (k-1)//2
        for ports in combinations(range(d),k):
            view = rows[:,np.asarray(ports)+1]
            # Inverting every literal merely interchanges the two levels.
            for mask in range(0,1<<k,2):
                flips = np.asarray(tuple(mask>>j&1 for j in range(k)))
                sign = 1-2*flips
                sums = view@sign+sum(flips)
                if any((sums<mid)|(sums>mid+1)):
                    continue
                for level in (mid,mid+1):
                    take = sums==level
                    for i,drop in enumerate(ports):
                        linear = {j:int(-sign[i]*sign[u]) for u,j in enumerate(ports) if u!=i}
                        offset = int(sign[i]*(level-sum(flips)))
                        yield take,drop,offset,linear


def run(p, arities, seconds):
    parent = compile_shared_inverse_leaf(p)
    parent = {k:parent[k] for k in PARENT_FIELDS}
    p,d,words,rows,left,right,x,y = _parent_chart(parent,None)
    neg = {w:(int(a),int(b)) for w,a,b in zip(words,x,y,strict=True)}
    if any(neg.get(w^((1<<d)-1))!=((-a)%p,(-b)%p) for w,(a,b) in neg.items()):
        raise ValueError('parent lacks signed complement symmetry')
    end = time.monotonic()+seconds
    supports = (4*(p*p-1).bit_length()-d)//(p-1).bit_length()
    unique,records,checked,rejected = set(),[],0,0
    for take,drop,offset,linear in affine_sections(rows,arities):
        if time.monotonic()>=end:
            break
        idx = tuple(map(int,np.flatnonzero(take)))
        key = (idx,drop)
        if key in unique:
            continue
        unique.add(key)
        axes = tuple(i for i in range(d) if i!=drop)
        sub = rows[take]
        if len(sub)!=(p-1)//2 or np.any(
                sub[:,drop+1]!=offset+sum(sub[:,j+1]*v for j,v in linear.items())):
            raise AssertionError('affine signed section did not retain exactly one root per orbit')
        reduced = sub[:,[0,*(j+1 for j in axes)]]
        decoders = []
        for vec in (left,right):
            v = vec[drop+1]
            decoders.append(np.array([vec[0]+offset*v,*(vec[j+1]+linear.get(j,0)*v for j in axes)]))
        try:
            _lift_root_labels(p,reduced,*decoders,x[take],y[take])
        except ValueError:
            rejected+=1
            continue
        for active in combinations(axes,supports):
            # A narrower admissible row is also in this search: extend its
            # support with zero coefficient pairs and remove them afterward.
            if time.monotonic()>=end:
                break
            checked+=1
            D = sub[:,[0,*(j+1 for j in active)]]
            for anchor,direction in _directions(D,x[take],y[take],p,range(1<<supports),
                                                require_full_support=False):
                A,B = direction[:supports+1],direction[supports+1:]
                keep = [j for j in range(supports) if A[j+1] or B[j+1]]
                trimmed = tuple(active[j] for j in keep)
                row = [int(v[j]) for v in (A,B) for j in (0,*(i+1 for i in keep))]
                a = sum((anchor>>j&1)<<i for i,j in enumerate(keep))
                records.append(dict(drop=drop,offset=offset,linear=linear,
                                    active_columns=trimmed,anchor=a,projective_row=row))
                # This is a feasibility screen, not a coefficient census.
                break
    return dict(prime=p,parent=inverse_leaf_fingerprint(parent),root_width=d,
                arities=tuple(arities),tested_support_width=supports,sections=len(unique),
                affine_correction_rejected=rejected,support_cases=checked,
                exhausted=time.monotonic()<end,records=records)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path)
    cli.add_argument('--primes',nargs='+',choices=(29,31),type=int,default=(29,31))
    cli.add_argument('--arities',nargs='+',choices=(3,5,7),type=int,default=(3,5))
    cli.add_argument('--seconds',type=int,choices=range(1,61),default=25)
    args = cli.parse_args()
    if args.output.exists():
        cli.error('fresh result file required')
    records = []
    for p in args.primes:
        row = run(p,args.arities,args.seconds)
        records.append(row)
        atomic_json(args.output,dict(records=records))
        print({k:v for k,v in row.items() if k!='records'},'choices',len(row['records']),flush=True)


if __name__=='__main__':
    main()

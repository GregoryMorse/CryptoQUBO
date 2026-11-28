"""Fit a sparse ternary successor correction in a signed-pair dictionary."""

import argparse
from itertools import combinations
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

import numpy as np

from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json


def echelon(matrix,columns):
    """Reduce over F_3, retaining the original order of the columns."""
    rank,pivots = 0,[]
    for col in columns:
        nz = np.flatnonzero(matrix[rank:,col])
        if not len(nz):
            continue
        head = rank+int(nz[0])
        matrix[[head,rank]] = matrix[[rank,head]]
        matrix[rank] = matrix[rank]*matrix[rank,col]%3
        c = matrix[:,col].copy()
        c[rank] = 0
        matrix = (matrix-c[:,None]*matrix[rank])%3
        pivots.append(col)
        rank += 1
        if rank==len(matrix):
            break
    return matrix,pivots


def fit(parent,*,trials=1,max_seconds=45):
    n,m = parent["variables"],parent["modulus"]
    words = parent["verification"]["all_zero_words"]
    if not 1<=n<=24 or not 1<=len(words)<=2500 or m>6561 or m%3:
        raise ValueError("bounded ternary parent menu exceeded")
    bits = np.array(words,dtype=np.int64)[:,None]>>np.arange(n)&1
    x = bits @ parent["left_weights"]+parent["left_offset"]
    y = bits @ parent["right_weights"]+parent["right_offset"]
    numerator = x*y-1
    if np.any(numerator%m):
        raise ValueError("parent zero is not an inverse")
    target = (-(x%3)*(numerator//m))%3
    affine = np.column_stack((np.ones(len(bits)),bits)).astype(np.int8)

    def feature(term):
        kind,i,j = term
        col = bits[:,i]*bits[:,j]
        return col if kind==1 else col*(1+bits[:,0])

    dictionary = [(k,i,j) for k in (1,2) for i,j in combinations(range(n),2) if k==1 or i!=0]
    linear_cols = n+1
    full = np.column_stack((affine,*map(feature,dictionary),target)).astype(np.int8)
    reduced,pivot = echelon(full,range(linear_cols))
    residual = reduced[len(pivot):,linear_cols:]
    keep = {}
    for i,col in enumerate(residual[:,:-1].T):
        nz = np.flatnonzero(col)
        if len(nz):
            key = bytes(col*col[nz[0]]%3)
            keep.setdefault(key,i)
    reps = list(keep.values())
    dictionary = [dictionary[i] for i in reps]
    reduced,pivots = echelon(residual[:,[*reps,residual.shape[1]-1]],range(len(reps)))
    rank = len(pivots)
    if np.any(reduced[rank:,-1]):
        return None
    matrix = reduced[:rank]
    price = np.array([t[0] for t in dictionary],dtype=np.int16)
    rng = np.random.default_rng(361)
    deadline = time.monotonic()+max_seconds
    best = None
    for trial in range(trials):
        if time.monotonic()>=deadline:
            break
        perm = (np.arange(len(dictionary)) if trial==0 else
                np.argsort(rng.random(len(dictionary))+(price==2)*0.07))
        ordered,p = echelon(matrix.copy(),perm)
        free = np.array(sorted(set(range(len(dictionary)))-set(p)),dtype=int)
        c = np.zeros(len(dictionary),dtype=np.int8)
        c[p] = ordered[:,-1]
        if len(free):
            kernel = np.zeros((len(free),len(dictionary)),dtype=np.int8)
            kernel[np.arange(len(free)),free] = 1
            kernel[:,p] = -ordered[:,free].T%3
            steps = np.vstack((kernel,-kernel%3))
            for _ in range(35):
                options = (c+steps)%3
                costs = (options!=0) @ price
                low = np.min(costs)
                if low>=(c!=0)@price:
                    break
                c = options[rng.choice(np.flatnonzero(costs==low))]
        chosen = [(*term,int(k)) for term,k in zip(dictionary,c) if k]
        gates = len({(i,j) for _,i,j,_ in chosen})+sum(k==2 for k,*_ in chosen)
        if best is not None and best["gates"]<=gates:
            continue
        rem = target.copy()
        for kind,i,j,k in chosen:
            rem -= k*feature((kind,i,j))
        block,where = echelon(np.column_stack((affine,rem%3)).astype(np.int8),range(linear_cols))
        linear = np.zeros(linear_cols,dtype=np.int64)
        linear[where] = block[:len(where),-1]
        if np.any((affine@linear-rem)%3):
            raise ValueError("candidate failed exact modular reevaluation")
        best = dict(parent_fingerprint=inverse_leaf_fingerprint(parent),parent_variables=n,
                    parent_modulus=m,modulus=3*m,gates=gates,variables=n+gates+2,
                    linear=linear.tolist(),terms=chosen,trial=trial,
                    dictionary_rank=rank,unique_nonaffine_columns=len(dictionary))
    return best


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--parent",type=int,choices=(3,9,27,81,243,729),default=729)
    p.add_argument("--trials",type=int,choices=range(1,126),default=1)
    a = p.parse_args()
    if a.output.exists():
        p.error("use a fresh search receipt")
    row = fit(compile_shared_inverse_leaf(a.parent),trials=a.trials)
    atomic_json(a.output,row if row is not None else {"status":"no_signed_pair_candidate"})
    print(row,flush=True)


if __name__=="__main__":
    main()

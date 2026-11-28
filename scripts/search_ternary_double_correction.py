"""Fit a two-digit ternary correction over the ring Z/9Z, without a solver."""

import argparse
from itertools import combinations
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

import numpy as np

from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, compile_shared_inverse_variant, inverse_leaf_fingerprint,
)
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_ternary_successor_correction import echelon


def solve9(matrix,target):
    """Eliminate unit pivots, then divide the remaining equations by three."""
    # Reduce before casting; truncating raw integer labels to int8 first
    # could change their residue modulo nine.
    a = (np.column_stack((matrix,target))%9).astype(np.int8)
    width = matrix.shape[1]
    pivot = []
    for j in range(width):
        r = len(pivot)
        nz = np.flatnonzero(a[r:,j]%3)
        if not len(nz):
            continue
        k = r+int(nz[0])
        a[[r,k]] = a[[k,r]]
        a[r] = a[r]*pow(int(a[r,j]),-1,9)%9
        c = a[:,j].copy()
        c[r] = 0
        a = (a-c[:,None]*a[r])%9
        pivot.append(j)
    r = len(pivot)
    if np.any(a[r:,-1]%3):
        return None
    free = np.array(sorted(set(range(width))-set(pivot)),dtype=int)
    if np.any(a[r:,:width]%3):
        raise AssertionError("ring elimination left a unit in the tail")
    tail,ip = echelon(a[r:][:,[*free,width]]//3,range(len(free)))
    if np.any(tail[len(ip):,-1]):
        return None
    answer = np.zeros(width,dtype=np.int64)
    answer[free[ip]] = tail[:len(ip),-1]
    answer[pivot] = (a[:r,-1]-a[:r,:width]@answer)%9
    if np.any((matrix@answer-target)%9):
        raise AssertionError("ring solution failed integer verification")
    return answer


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    args = p.parse_args()
    if args.output.exists():
        p.error("use a fresh receipt")
    bank = json.loads(SHARED_CATALOG.read_bytes())
    results = []
    for source in (*bank["entries"],*bank.get("coefficient_frontier_variants",())):
        if source["modulus"]!=729:
            continue
        leaf = compile_shared_inverse_variant(source)
        n = leaf["variables"]
        words = leaf["verification"]["all_zero_words"]
        b = np.array(words,dtype=np.int64)[:,None]>>np.arange(n)&1
        x = b@leaf["left_weights"]+leaf["left_offset"]
        y = b@leaf["right_weights"]+leaf["right_offset"]
        if np.any((x*y-1)%729):
            raise ValueError("base zero did not satisfy the raw inverse identity")
        rhs = -((x*y-1)//729)
        terms = [(kind,i,j) for kind in (1,2) for i,j in combinations(range(n),2) if kind==1 or i]
        design = np.column_stack((np.ones(len(b),dtype=np.int64),b,
                 *[b[:,i]*b[:,j]*(1 if kind==1 else 1+b[:,0]) for kind,i,j in terms]))
        rx,ly = (x%9)[:,None]*design%9,(y%9)[:,None]*design%9
        one = solve9(rx,rhs)
        both = solve9(np.column_stack((rx,ly)),rhs)

        def row(values):
            return (None if values is None else
                    dict(affine=values[:n+1].tolist(),terms=[(*t,int(v))
                         for t,v in zip(terms,values[n+1:]) if v],
                         coefficients=int(np.count_nonzero(values))))

        d = design.shape[1]
        result = dict(parent_fingerprint=inverse_leaf_fingerprint(leaf),width=n,rows=len(words),
                      right_only=row(one),
                      split=None if both is None else {"right":row(both[:d]),"left":row(both[d:])},
                      qubo_leaf_constructed=False)
        results.append(result)
        print(n, None if one is None else int(np.count_nonzero(one)),flush=True)
    atomic_json(args.output,results)


if __name__=="__main__":
    main()

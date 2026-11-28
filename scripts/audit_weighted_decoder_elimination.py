"""Try exact modular removal of each private digit in a typed dyadic lift."""

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

import numpy as np

from compiler.two_bit_tangent_lift import BLOCK_BITS
from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint, verify_shared_leaf_certificate
from scripts.polish_streaming_fixed_leaf import atomic_json


def row_module(matrix,modulus):
    """A short generating set over Z/2^k using only invertible row operations."""
    a = np.asarray(matrix,dtype=np.int64).copy() & (modulus-1)
    start = 0
    while start<a.shape[0]:
        residual = a[start:]
        v = residual & -residual
        v[v==0]=modulus
        i,j = np.unravel_index(v.argmin(),v.shape)
        scale = int(v[i,j])
        if scale==modulus:
            break
        r = int(i)+start
        a[[r,start]] = a[[start,r]]
        odd = int(a[start,j])//scale
        a[start] = (a[start]*pow(odd,-1,modulus))&(modulus-1)
        if a[start,j]!=scale or np.any(a[start+1:,j]%scale):
            raise AssertionError("minimal-valuation row pivot was not exact")
        factors = a[start+1:,j]//scale
        a[start+1:] = (a[start+1:]-factors[:,None]*a[start])&(modulus-1)
        if np.any(a[start+1:,j]):
            raise AssertionError("row elimination left a pivot entry")
        start += 1
    return a[:start].copy()


def audit(point):
    m,n = point["modulus"],point["variables"]
    lift = point["affine_port_lift"]
    digits = BLOCK_BITS[lift["format"]]
    parent_n = lift["parent"]["variables"]
    spec = lift["spec"]
    if (m>131072 or digits!=3 or spec.get("bundles")
            or n!=parent_n+len(spec["cells"])+digits):
        raise ValueError("three-bit tangent lift with private count cells required")
    proof = verify_shared_leaf_certificate(point)
    words = proof["all_zero_words"]
    orbit = 1<<(n-digits)
    low = [w for w in words if w<orbit]
    if len(words)!=len(low)*(1<<digits) or len(low)!=m//16:
        raise ValueError("unexpected exact orbit coverage")
    # High orbit bits are independent. The low words and three individual
    # changes from one low word generate all affine evaluation rows.
    representatives = (*low,*(low[0]|(orbit<<i) for i in range(digits)))
    b = ((np.asarray(representatives,dtype=np.uint64)[:,None]
          >>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    b = np.c_[np.ones(len(b),dtype=np.int64),b]
    rows = row_module(b,m)
    scans = []
    for j in range(parent_n,n-digits):
        keep = [i for i in range(n+1) if i!=j+1]
        avail = rows[:,keep].tolist()
        changes = {}
        for side in ("left","right"):
            weight = point[side+"_weights"][j]
            rhs = (rows[:,j+1]*weight)%m
            sol = solve_power_of_two_modular_linear_system(avail,rhs.tolist(),m)
            if sol is None:
                changes[side]=None
            else:
                a = np.asarray(sol.particular,dtype=np.int64)
                if np.any((b[:,keep]@a-weight*b[:,j+1])%m):
                    raise AssertionError("modular omission disagrees with verified orbit basis")
                changes[side]=sol.particular
        scans.append(dict(axis=j,weights=[point[f"{s}_weights"][j] for s in ("left","right")],
                          replacements=changes,removable=all(x is not None for x in changes.values())))
    return dict(modulus=m,variables=n,fingerprint=inverse_leaf_fingerprint(point),
                verified_zero_words=len(words),orbit_basis_rows=len(b),row_module_generators=len(rows),
                scans=scans,removable=sum(x["removable"] for x in scans),
                scope="retain the existing zero chart and all but one private count digit")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",type=Path)
    p.add_argument("output",type=Path)
    a = p.parse_args()
    if a.output.exists():
        p.error("fresh audit receipt required")
    point = json.loads(a.input.read_bytes())["best"]["certificate"]
    r = audit(point)
    atomic_json(a.output,r)
    print({k:v for k,v in r.items() if k!="scans"},flush=True)


if __name__ == "__main__":
    main()

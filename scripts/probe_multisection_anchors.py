"""Search anchored directions that use redundant root representations."""

import argparse
import json
from itertools import combinations
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.modular_boolean_dictionary import nullspace_mod_prime
from compiler.prime_square_parent_lift import _lift_root_labels, _nonzero_direction
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint, verify_shared_leaf
from scripts.admit_anchored_prime_squares import candidate_parents
from scripts.polish_streaming_fixed_leaf import atomic_json


def probe(parent):
    p,d = parent["modulus"],parent["variables"]
    if not 1<=d<=13:
        raise ValueError("outside bounded root-cube screen")
    words = verify_shared_leaf(parent)["all_zero_words"]
    rows = np.array([(1,*(w>>i&1 for i in range(d))) for w in words],dtype=np.int64)
    l,r = (np.array([parent[f"{s}_offset"],*parent[f"{s}_weights"]])
           for s in ("left","right"))
    x,y = rows@l%p,rows@r%p
    fibers = [np.flatnonzero(x==a) for a in range(1,p)]
    if max(map(len,fibers))<2 or not all(len(a) for a in fibers):
        raise ValueError("not a complete multi-section chart")
    # A zero in one encoding of a root is allowed. At least one word
    # per decoded root must have a unit direction to cover the full digit.
    try:
        _lift_root_labels(p,rows,l,r,x,y)
    except ValueError:
        return dict(status="no_affine_root_correction",words=len(words))
    limit = (4*(p*p-1).bit_length()-d)//(p-1).bit_length()
    counts = dict(supports=0,full_fiber_supports=0,anchors=0)
    for s in range(1,min(d,limit)+1):
        k = s+1
        for cols in combinations(range(d),s):
            counts["supports"] += 1
            D = rows[:,[0,*(j+1 for j in cols)]]
            N = nullspace_mod_prime(np.column_stack((-y[:,None]*D,x[:,None]*D)),p)
            A = D@N[:,:k].T%p
            if not all(np.any(A[g]) for g in fibers):
                continue
            counts["full_fiber_supports"] += 1
            for w in range(1<<s):
                counts["anchors"] += 1
                b = np.array([1,*(w>>i&1 for i in range(s))])
                T = nullspace_mod_prime(np.stack((N[:,:k]@b,N[:,k:]@b)),p)
                projected = A@T.T%p
                active = projected.any(axis=1)
                if not all(active[g].any() for g in fibers):
                    continue
                choose = [g[np.flatnonzero(active[g])[0]] for g in fibers]
                direction = _nonzero_direction(D[choose],T@N%p,p)
                if direction is None:
                    raise AssertionError("exact per-fiber witnesses must allow a nonzero direction")
                return dict(status="direction_found",words=len(words),support_limit=limit,
                            columns=cols,anchor=w,direction=list(map(int,direction)),counts=counts)
    return dict(status="no_covering_anchored_direction",words=len(words),support_limit=limit,counts=counts)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("screen",type=Path)
    cli.add_argument("output",type=Path)
    cli.add_argument("archives",nargs="+",type=Path)
    a = cli.parse_args()
    if a.output.exists():
        cli.error("fresh output required")
    wanted = {r["parent"] for r in json.loads(a.screen.read_bytes())["records"]
              if r.get("unsupported")=="one verified zero word per parent inverse pair required"}
    pool = {}
    for path in a.archives:
        for parent in candidate_parents(json.loads(path.read_bytes())):
            if parent["modulus"] in (29,31) and (f:=inverse_leaf_fingerprint(parent)) in wanted:
                pool.setdefault(f,parent)
    if set(pool)!=wanted:
        raise ValueError("missing selected archive rows")
    records = []
    for k,parent in pool.items():
        x = dict(prime=parent["modulus"],parent=k,**probe(parent))
        records.append(x)
        print(x["prime"],k[:12],x["status"],flush=True)
    atomic_json(a.output,dict(records=records))


if __name__=="__main__":
    main()

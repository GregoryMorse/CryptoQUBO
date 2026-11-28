"""Exact all-gauge coefficient optimization of a small verified inverse leaf."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, complement_shared_leaf, compile_shared_inverse_leaf,
    inverse_leaf_fingerprint, metrics, shared_leaf_rank, verify_shared_leaf)
from scripts.compress_catalog_affine_ports import digest
from scripts.polish_streaming_fixed_leaf import atomic_json


def gauge_between(source, target):
    n, m = source["variables"],source["modulus"]
    mask = 0
    for i in range(n):
        native = tuple(source[s+"_weights"][i] for s in ("left","right"))
        actual = tuple(target[s+"_weights"][i] for s in ("left","right"))
        if actual != native:
            if actual != tuple((-w)%m for w in native):
                raise ValueError("candidate is not a gauge of the original decoder")
            mask |= 1<<i
    chart = complement_shared_leaf(source,mask)
    if any(chart[s+"_offset"]!=target[s+"_offset"] for s in ("left","right")):
        raise ValueError("candidate changed a gauged affine offset")
    return mask


def gauge_sweep(leaf,chunk=8192):
    n = leaf["variables"]
    if not 1 <= n <= 20 or not 1 <= chunk <= 16384 or sum(map(abs,leaf["coefficients"])) >= 1<<54:
        raise ValueError("finite exact gauge sweep budget required")
    c,h,edges = _zero_auxiliary_terms(leaf["coefficients"],n)
    h = np.asarray(h,dtype=np.int64)
    q = np.zeros((n,n),dtype=np.int64)
    for (i,j),v in edges.items():
        q[i,j]=q[j,i]=v
    pair = np.max(np.abs(q),initial=0)
    supports = sum(v!=0 for v in edges.values())
    pair_l1 = sum(map(abs,edges.values()))
    best = None
    best_zero = None
    for start in range(0,1<<n,chunk):
        w = np.arange(start,min(start+chunk,1<<n),dtype=np.int64)
        B = (w[:,None]>>np.arange(n,dtype=np.int64))&1
        N = B@q
        C = c+B@h+np.sum(N*B,axis=1)//2
        H = (N+h)*(1-2*B)
        peak = np.maximum(np.maximum(np.max(np.abs(H),axis=1),np.abs(C)),pair)
        nnz = np.count_nonzero(H,axis=1)+(C!=0)+supports
        l1 = np.abs(H).sum(axis=1)+np.abs(C)+pair_l1
        # In this catalog, the same-affine-decoder priority precedes nnz.
        # It depends on the gauge, so resolve it for all local-minimum caps.
        if best is None or peak.min() <= best[0][2]:
            cap = peak.min()
            # Only complementary weight pairs can make the two multisets
            # equal; when their absolute residue-class counts differ, the
            # flag is always false and the vectorized rank gives one winner.
            invariants = [sorted(min(v,(-v)%leaf["modulus"]) for v in leaf[s+"_weights"])
                          for s in ("left","right")]
            candidates = np.flatnonzero(peak==cap)
            if invariants[0]!=invariants[1]:
                candidates = [min(candidates,key=lambda i:(nnz[i],l1[i],w[i]))]
            for i in candidates:
                out = complement_shared_leaf(leaf,int(w[i]))
                rank = shared_leaf_rank(out)
                if (rank[2],rank[4],rank[5]) != (peak[i],nnz[i],l1[i]):
                    raise AssertionError("vectorized gauge expansion disagreed")
                point = (rank,int(w[i]))
                if best is None or point < best:
                    best = point
        z = C==0
        if np.any(z):
            minimum = int(np.min(peak[z]))
            best_zero = minimum if best_zero is None else min(best_zero,minimum)
    rank,word = best
    child = complement_shared_leaf(leaf,word)
    child["verification"] = verify_shared_leaf(child)
    child["metrics"] = metrics(child)
    return dict(gauges=1<<n, pair_invariant=int(pair), best_pinned_zero_or_other_zero_cap=best_zero,
                winning_gauge=word, minimum_raw_cap=rank[2], selected_rank=rank),child


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--use-pair-certificate",action="store_true")
    a = p.parse_args()
    if a.output.exists():
        p.error("fresh audit required")
    case = json.loads(a.source.read_bytes())
    stamp = digest(SHARED_CATALOG)
    source = compile_shared_inverse_leaf(case["modulus"])
    if case["parent_fingerprint"] != inverse_leaf_fingerprint(source) or case["source_shared_sha256"] != stamp:
        raise ValueError("stale native source")
    leaf = case["pair_certificate"] if a.use_pair_certificate else case["candidate"]
    affine_gauge = gauge_between(source,leaf)
    leaf["verification"] = verify_shared_leaf(leaf)
    scope, child = gauge_sweep(leaf)
    child["construction_type"] = "exact_all_gauge_projective_leaf_refit"
    g = affine_gauge^scope["winning_gauge"]
    assert gauge_between(source, child)==g
    if digest(SHARED_CATALOG)!=stamp:
        raise ValueError("catalog changed during the audit")
    atomic_json(a.output,dict(status="verified",modulus=source["modulus"],copies=0,cap=scope["minimum_raw_cap"],
        candidate=child,source_shared_sha256=stamp,parent_fingerprint=inverse_leaf_fingerprint(source),
        profiles=[dict(axes=[],gauge=g)],source_sha256=digest(a.source),audit=scope))
    print(source["modulus"],scope,flush=True)


if __name__ == "__main__":
    main()

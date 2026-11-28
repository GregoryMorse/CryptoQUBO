"""Transport a fixed-chart exact dual to the entire one-fiber switch menu."""

import argparse
from collections import defaultdict
from fractions import Fraction
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, complement_shared_leaf
from scripts.audit_gauge_free_leaf_caps import cut_features, verify_bound
from scripts.fit_flexible_projective_fibers import inverse_fibers
from scripts.polish_streaming_fixed_leaf import atomic_json


def transported_residual(R, weights, old_features, candidate_features):
    """Replace old-zero rows in a dual by one new required zero row."""
    return np.asarray(R)-weights@old_features+np.sum(weights)*candidate_features


def census(source, record, caps):
    proof = record["certificate"]
    old_bound = verify_bound(source,record)
    R = np.asarray(proof["residual"],dtype=np.int64)
    mass = proof["gap_upper_denominator"]
    g = record["gauge_for_audit"]
    n,m = source["variables"],source["modulus"]
    chart = complement_shared_leaf(source,g)
    fibers = inverse_fibers(chart)
    labels = {w:k for k,ws in fibers.items() for w in ws}
    canonical = lambda w:min(w,w^((1<<n)-1))
    known = {canonical(w^g) for w in source["verification"]["all_zero_words"]}
    anchor = labels[0]
    beta = defaultdict(list)
    for w,b in proof["zero_multipliers"]:
        w = canonical(w)
        if w not in known:
            raise AssertionError("unverified zero multiplier entering transport")
        beta[labels[w]].append((w,b))
    groups = []
    for k,ws in sorted(fibers.items()):
        if k==anchor:
            continue
        alt = [w for w in ws if w not in known]
        if not alt:
            continue
        w,t = zip(*beta[k]) if beta[k] else ([],[])
        S = transported_residual(R,np.asarray(t,dtype=np.int64),cut_features(n,w),cut_features(n,alt))
        norms = np.abs(S).sum(axis=1)
        blocked = {c:int(np.count_nonzero(norms*c<mass)) for c in caps}
        groups.append(dict(fiber=k,alternatives=len(alt),exactly_excluded=blocked,
                           min_transferred_pair_bound=str(Fraction(mass,int(norms.max()))) if norms.max() else "infeasible",
                           dual_weight_sum=sum(t)))
    return dict(modulus=m,previous_pair_bound=str(old_bound),anchor_fiber=anchor,records=groups,
                total_alternatives=sum(r["alternatives"] for r in groups),
                excluded={c:sum(r["exactly_excluded"][c] for r in groups) for c in caps},
                scope="One switched complement fiber, all other old witnesses (including the origin) still required. Bound applies over reals to the fixed decoder under any gauge.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    a = p.parse_args()
    if a.output.exists():
        p.error("fresh audit required")
    payload = json.loads((ROOT/"research_results/compact_campaign_20261001/round2804/gauge_invariant_caps.json").read_bytes())
    rows = []
    for m,caps in [(59,(64,90,110,123)),(67,(64,80,88,89,95))]:
        record = next(d for d in payload["records"] if d["modulus"]==m)
        result = census(compile_shared_inverse_leaf(m),record,caps)
        rows.append(result)
        print(m,result["total_alternatives"],result["excluded"],flush=True)
    atomic_json(a.output,dict(records=rows))


if __name__=="__main__":
    main()

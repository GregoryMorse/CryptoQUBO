"""Audit whether a catalog inverse leaf lifts without fresh root bits.

Both the exact divisibility correction and a sparse projective Hensel
direction are tested over the base field. This probe does not synthesize
a new root domain or discard duplicate zero-energy rows.
"""

import argparse
from itertools import combinations
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, SHARED_MAXQ2_CATALOG, inverse_leaf_fingerprint, residues,
    verify_shared_leaf_certificate,
)
from scripts.search_affine_prime_square_chart import apply_rows, bits, solve_mod_rows


def probe(point, p):
    d, m = point["variables"], p*p
    words = verify_shared_leaf_certificate(point)["all_zero_words"]
    states = [bits(d,w) for w in words]
    root = [residues(point,state) for state in states]
    rows = [(1,*s) for s in states]
    l, r = ([point[side+"_offset"],*point[side+"_weights"]] for side in ("left","right"))
    lift_l, lift_r = (apply_rows(rows, v, m) for v in (l,r))
    M = [(*[y*b for b in v], *[x*b for b in v]) for v,(x,y) in zip(rows,root)]
    delta = [(1-x*y)//p for x,y in zip(lift_l,lift_r)]
    high = solve_mod_rows(M,delta,p)
    supports = []
    for width in range(d+1):
        for indices in combinations(range(d),width):
            sub = [(1,*(s[i] for i in indices)) for s in states]
            # The nullspace of [x*B - y*A] supplies both affine rows.
            # A nonzero evaluation for every root is then necessary.
            # Left annihilator of the column transpose, by exact elimination.
            H = [(*[-y*b for b in v],*[x*b for b in v]) for v,(x,y) in zip(sub,root)]
            K = solve_mod_rows(list(zip(*H)),None,p)
            if not K:
                continue
            first = [apply_rows(sub,f[:width+1],p) for f in K]
            if not all(any(v[i] for v in first) for i in range(len(root))):
                continue
            supports.append(dict(columns=indices, projective_dimension=len(K),
                                 exists_without_zero_by_union_bound=len(set(tuple(v[i] for v in first)
                                                                            for i in range(len(root))))<p))
        if supports:
            break
    return dict(prime=p, variables=d, fingerprint=inverse_leaf_fingerprint(point),
                parent_zeros=len(words), covers=len(set(root)), exact_root_lift=high is not None,
                root_lift=high, active_minimum=len(supports[0]["columns"]) if supports else None,
                supports=supports)


def antipodal_attachment_bound(point):
    """Count the mandatory code words of a signed-parent multiplier attachment.

    A code must determine its inverse-square class. For any QUBO E(r,c),
    E(r,c)+E(~r,c) separates into a function of r and one of c. If two
    antipodal parent pairs each share one code, swapping their codes
    gives two further zero pairs by nonnegativity. Therefore at most
    one antipodal class can share a code between signs. This assumes
    the original parent bits stay exposed in the root penalty and
    that no other state bits mediate the attachment.
    """
    from collections import defaultdict

    p,d = point["modulus"],point["variables"]
    z = verify_shared_leaf_certificate(point)["all_zero_words"]
    if len(z)!=p-1:
        raise ValueError("one parent zero word per unit required")
    inverse = {residues(point,bits(d,w))[0]:w for w in z}
    full = (1<<d)-1
    forced = sum(inverse[x]^inverse[p-x]==full for x in range(1,(p+1)//2))
    candidates = defaultdict(list)
    for w in range(1<<d):
        x,y = residues(point,bits(d,w))
        if x*y%p==1:
            candidates[x].append(w)
    if set(candidates)!=set(inverse):
        raise AssertionError("did not enumerate the original affine decoder")
    forced_after = sum(all(w^v==full for w in candidates[x] for v in candidates[p-x])
                       for x in range(1,(p+1)//2))
    classes = (p-1)//2
    return dict(prime=p,variables=d,square_classes=classes,parent_antipodal=forced,
                minimum_control_words=classes+max(0,forced-1),
                minimum_antipodal_with_new_transversal=forced_after,
                resectioned_lower_bound=classes+max(0,forced_after-1),
                semantic_nonunique_fibers={x:w for x,w in candidates.items() if len(w)>1})


def audit_native_root_sections(point):
    """Exact positive penalties or Farkas certificates for small fixed labels."""
    from itertools import product
    import math
    import numpy as np
    from scripts.probe_quinary_shared_separator import dual_certificate
    from scripts.search_affine_prime_square_chart import domain_penalty

    p,d = point["modulus"],point["variables"]
    # Do not materialize a large search or feature matrix.
    if not 1<=d<=8:
        raise ValueError("section audit requires at most eight parent bits")
    order = list(range(1,p))
    reps = {x:[] for x in order}
    values = tuple(bits(d,w) for w in range(1<<d))
    for w,row in enumerate(values):
        x,y = residues(point,row)
        if x*y%p==1:
            reps[x].append(w)
    if not all(reps.values()) or math.prod(map(len,reps.values()))>256:
        raise ValueError("incomplete decoder or too many native root sections")
    matrix = np.array([(1,*r,*(r[i]*r[j] for i,j in combinations(range(d),2)))
                       for r in values],dtype=np.int64)
    records = []
    for good in product(*(reps[x] for x in order)):
        bad = sorted(set(range(1<<d))-set(good))
        antipodal = sum(u^v==(1<<d)-1 for u,v in zip(good[:p//2],good[::-1]))
        row = dict(words=good,antipodal_classes=antipodal)
        q = domain_penalty(d,good,threads=1)
        if q is not None:
            row.update(status="exact_integer_penalty",coefficients=q)
        else:
            cert = dual_certificate(matrix[bad],np.ones(len(bad),dtype=np.int64),
                                    matrix[list(good)],2.0,threads=1)
            if cert:
                cert["bad_words"] = bad
                row.update(status="exact_infeasibility_of_this_section",dual=cert)
            else:
                row.update(status="not_resolved")
        records.append(row)
    return dict(parent=inverse_leaf_fingerprint(point),prime=p,variables=d,root_order=order,
                records=records)


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("primes", type=int, nargs="+")
    mode = a.add_mutually_exclusive_group()
    mode.add_argument("--feature-replacement", action="store_true",
                      help="test one new Boolean feature plus any three parent columns")
    mode.add_argument("--antipodal-bound", action="store_true",
                      help="report the signed-parent incompatibility of too few multiplier codes")
    args = a.parse_args()
    seen = set()
    for path in (SHARED_CATALOG,SHARED_MAXQ2_CATALOG):
        payload = json.loads(path.read_bytes())
        for row in (*payload["entries"],*payload.get("coefficient_frontier_variants",[])):
            p = row["modulus"]
            if p not in args.primes or (f := inverse_leaf_fingerprint(row)) in seen:
                continue
            seen.add(f)
            if args.feature_replacement:
                print(json.dumps(search_replacement(row,p)),flush=True)
            elif args.antipodal_bound:
                print(json.dumps(antipodal_attachment_bound(row)),flush=True)
            else:
                print(json.dumps(probe(row,p)),flush=True)


def search_replacement(point, p):
    """Exhaust the possible one-bit replacements by enumerating pivot RHSs."""
    from itertools import product
    import numpy as np
    from scripts.search_affine_prime_square_chart import domain_penalty

    d = point["variables"]
    words = verify_shared_leaf_certificate(point)["all_zero_words"]
    if len(words) >= p or d > 12:
        raise ValueError("requires at most p-1 root words on a small parent cube")
    states = [bits(d,w) for w in words]
    ratios = [pow(residues(point,s)[0],-2,p) for s in states]
    count = dict(supports=0, raw_affine_choices=0, nonzero_direction=0,
                 distinct_domains=0, exact_domain=0)
    best, cache = None, {}
    for cols in combinations(range(d),3):
        count["supports"] += 1
        sub = [(1,*(s[i] for i in cols)) for s in states]
        # r*A_base-B_base = (b_new-r*a_new)*f.
        M = [(*[r*v for v in row],*[-v for v in row]) for r,row in zip(ratios,sub)]
        pivot = []
        for i,row in enumerate(M):
            if not pivot or solve_mod_rows(list(zip(*(M[j] for j in pivot))),row,p) is None:
                pivot.append(i)
        transversal = list(zip(*(M[j] for j in pivot)))
        mix = np.asarray([solve_mod_rows(transversal,row,p) for row in M],dtype=np.int32)
        # Affine alternatives that have the same forced differences.
        ker = solve_mod_rows(list(zip(*M)),None,p)
        variants = np.asarray([
            [sum(c*v for c,v in zip(a,z)) % p for z in zip(*ker)]
            for a in product(range(p), repeat=len(ker))
        ] if ker else [[0]*8],dtype=np.int32)
        S = np.asarray(sub,dtype=np.int32)
        for ca,cb in [(1,q) for q in range(p)]+[(0,1)]:
            f_coeff = np.asarray([(cb-ca*v)%p for v in ratios],dtype=np.int32)
            choices = np.asarray(list(product((0,1),repeat=len(pivot))),dtype=np.int32)
            rhs = ((choices*f_coeff[pivot]) @ mix.T) % p
            for row in np.unique(rhs[np.all((rhs==0) | (rhs==f_coeff),axis=1)],axis=0):
                count["raw_affine_choices"] += 1
                ab = solve_mod_rows(M,[int(v) for v in row],p)
                assert ab is not None
                F = [[0,1] if q==0 else [int(v!=0)] for q,v in zip(f_coeff,row)]
                for base in ab+variants:
                    av = S@base[:4]
                    for f in product(*F):
                        if not all((av+ca*np.asarray(f))%p):
                            continue
                        count["nonzero_direction"] += 1
                        wide = tuple(w+(x<<d) for w,x in zip(words,f))
                        if wide not in cache:
                            cache[wide] = domain_penalty(d+1,wide)
                            count["distinct_domains"] += 1
                        q = cache[wide]
                        if q is None:
                            continue
                        count["exact_domain"] += 1
                        if best is None or max(map(abs,q)) < max(map(abs,best["penalty"])):
                            best = dict(columns=cols, left=[*map(int,base[:4]),ca],
                                        right=[*map(int,base[4:]),cb], words=wide, penalty=q)
    return dict(prime=p,parent=inverse_leaf_fingerprint(point), variables=d,
                counts=count, best=best)


if __name__ == "__main__":
    main()

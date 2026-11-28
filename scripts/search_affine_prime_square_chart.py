"""Find a small signed-root chart for an odd-prime-square inverse leaf.

Only the multiplier must be affine in the original chart bits. Up to one
extra Boolean column may encode both affine root rows. Its value and the
chart domain are enforced together by a nonnegative quadratic penalty.
With --split-ratio, enumerate denominator/numerator pairs on a full cube
instead: only the ratio needs to equal the inverse square.
"""

import argparse
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
import json
from math import lcm
import warnings

import numpy as np
from scipy.optimize import linprog


def solve_mod_rows(rows, rhs, p):
    """A particular solution or None, and optionally a left annihilator."""
    n, m = len(rows), len(rows[0])
    if rhs is None:
        aug = [list(r) + [int(i == j) for j in range(n)] for i, r in enumerate(rows)]
    else:
        aug = [list(r) + [v] for r, v in zip(rows, rhs)]
    aug = [[v % p for v in r] for r in aug]
    k, pivots = 0, []
    for j in range(m):
        lead = next((i for i in range(k,n) if aug[i][j]), None)
        if lead is None:
            continue
        aug[k], aug[lead] = aug[lead], aug[k]
        inv = pow(aug[k][j], -1, p)
        aug[k] = [v*inv % p for v in aug[k]]
        for i, row in enumerate(aug):
            if i != k and (v := row[j]):
                aug[i] = [(a-v*b) % p for a,b in zip(row, aug[k])]
        k += 1
        pivots.append(j)
    if rhs is None:
        return [r[m:] for r in aug[k:]]
    if any(r[-1] for r in aug[k:]):
        return None
    result = [0]*m
    for i,j in enumerate(pivots):
        result[j] = aug[i][-1]
    return result


def apply_rows(a, b, p):
    return tuple(sum(v*w for v,w in zip(r,b)) % p for r in a)


def collinear(a,b,p):
    j = next((i for i,v in enumerate(a) if v), None)
    return j is None or all((x*b[j]-y*a[j]) % p == 0 for x,y in zip(a,b))


def bits(n, w):
    return tuple(w >> j & 1 for j in range(n))


def domain_penalty(width, words, *, threads=None):
    """Accept only an exact integer penalty. LP failure is not a proof."""
    features = [
        [1, *row, *(row[i]*row[j] for i,j in combinations(range(width),2))]
        for row in [bits(width,w) for w in range(1 << width)]
    ]
    features = np.array(features, dtype=np.int64)
    bad = sorted(set(range(1 << width)) - set(words))
    # Bound raw coefficients while leaving the constant unconstrained.
    nv = features.shape[1]
    a = np.zeros((2*(nv-1), nv+1))
    a[:nv-1, 1:nv] = np.eye(nv-1)
    a[nv-1:, 1:nv] = -np.eye(nv-1)
    a[:, nv] = -1
    bad_rows = np.column_stack((features[bad], np.zeros(len(bad))))
    good_rows = np.column_stack((features[list(words)], np.zeros(len(words))))
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Unrecognized options detected.*")
        res = linprog([0]*nv+[1], A_ub=np.vstack((a, -bad_rows)),
                      b_ub=[0]*len(a)+[-1]*len(bad),
                      A_eq=good_rows, b_eq=[0]*len(words),
                      bounds=[(None,None)]*nv+[(0,None)], method="highs",
                      options={"threads":threads} if threads is not None else None)
    if not res.success:
        return None
    frac = [Fraction(float(v)).limit_denominator(1024) for v in res.x[:nv]]
    d = lcm(*(f.denominator for f in frac))
    ip = [int(f*d) for f in frac]
    # Python ints intentionally: the exact check must not overflow.
    ev = [sum(x*int(y) for x,y in zip(ip, row)) for row in features]
    if any(ev[w] for w in words) or min(ev[w] for w in bad) < 1:
        return None
    return ip


def charts(prime):
    p, n = prime, 4
    roots = tuple(range(1,(p+1)//2))
    inverse = tuple(pow(r,-1,p) for r in roots)
    target = tuple(v*v % p for v in inverse)
    if len(roots) > 9:
        raise ValueError("this small exact chart generator is bounded to p<=19")
    positions = {v:k for k,v in enumerate(target)}
    feature_rows = tuple((1, *bits(n,w)) for w in range(1 << n))
    for slopes in combinations_with_replacement(range(1,(p+1)//2),n):
        values = apply_rows(feature_rows,(0,*slopes),p)
        for offset in range(p):
            fibers = [[] for _ in target]
            for w,v in enumerate(values):
                if (i := positions.get((v+offset)%p)) is not None:
                    fibers[i].append(w)
            for words in product(*fibers):
                yield (offset, *slopes), words


def search(prime):
    p, n = prime, 4
    roots = tuple(range(1,(p+1)//2))
    inverse = tuple(pow(r,-1,p) for r in roots)
    slope_words = len(roots)
    signs = [tuple(1-2*b for b in bits(slope_words,s)) for s in range(0, 1 << slope_words, 2)]
    signed_pairs = [(tuple(r*v for r,v in zip(roots,s)), tuple(r*v for r,v in zip(inverse,s))) for s in signs]
    all_features = tuple(bits(slope_words, g) for g in range(1, (1 << slope_words)-1, 2))
    checked_domains = {}
    counts = dict(charts=0, roots_affine=0, one_extra=0, lifted=0, verified=0)
    for slopes, words in charts(p):
        counts["charts"] += 1
        rows = tuple((1,*bits(n,w)) for w in words)
        K = solve_mod_rows(rows,None,p)
        extensions = None
        for r, b in signed_pairs:
            ar, ab = apply_rows(K,r,p), apply_rows(K,b,p)
            if not collinear(ar,ab,p):
                continue
            counts["roots_affine"] += 1
            if extensions is None:
                extensions = [(g, apply_rows(K,g,p)) for g in all_features]
            residual = ar if any(ar) else ab
            for g, ag in extensions:
                if not any(ag) or not collinear(ag,residual,p):
                    continue
                counts["one_extra"] += 1
                rws = tuple((*row, v) for row,v in zip(rows,g))
                a0 = solve_mod_rows(rws,r,p)
                b0 = solve_mod_rows(rws,b,p)
                aa = apply_rows(rws,a0,p*p)
                bb = apply_rows(rws,b0,p*p)
                trows = tuple([*(bi*v for v in row), *(ai*v for v in row)]
                              for ai,bi,row in zip(aa,bb,rws))
                lift = solve_mod_rows(trows,[(1-ai*bi)//p for ai,bi in zip(aa,bb)],p)
                if lift is None:
                    continue
                counts["lifted"] += 1
                wider = tuple(w+(v<<n) for w,v in zip(words,g))
                key = tuple(sorted(wider))
                if key not in checked_domains:
                    checked_domains[key] = domain_penalty(n+1,key)
                energy = checked_domains[key]
                if energy is None:
                    continue
                counts["verified"] += 1
                a = [v+p*u for v,u in zip(a0,lift)]
                b = [v+p*u for v,u in zip(b0,lift[len(a0):])]
                assert all(u*v % (p*p) == 1 for u,v in zip(apply_rows(rws,a,p*p),apply_rows(rws,b,p*p)))
                yield dict(prime=p, slopes=slopes, words=wider, left=a, right=b,
                           root_penalty=energy, counts=dict(counts))
    yield dict(prime=p, counts=counts, domain_probes=len(checked_domains), terminal=True)


def search_split_ratio(p):
    """Cover every nonzero square exactly once on a full three-bit cube.

    The origin can be normalized to 1 in both rows: common scaling makes
    the first value of A one; scaling B by a square permutes the slopes.
    """
    squares = {i*i % p for i in range(1, (p+1)//2)}
    if len(squares) != 8:
        raise ValueError("eight distinct inverse squares required")
    rows = tuple((1,*bits(3,w)) for w in range(8))
    buckets = defaultdict(list)
    inverses = {i: pow(i,-1,p) for i in range(1,p)}
    for w in product(range(p), repeat=3):
        values = apply_rows(rows, (1,*w), p)
        if all(values):
            buckets[tuple(v in squares for v in values)].append((w, values))
    count, disjoint = 0, []
    for group in buckets.values():
        for (a, av),(b,bv) in combinations(group,2):
            ratio = tuple(y*inverses[x] % p for x,y in zip(av,bv))
            if len(set(ratio)) != 8:
                continue
            count += 1
            if not any(x and y for x,y in zip(a,b)):
                disjoint.append({"left": (1,*a), "right": (1,*b), "ratio": ratio})
    return dict(prime=p, masks=len(buckets), rows=sum(map(len,buckets.values())),
                unordered_matches=count, disjoint=disjoint)


def census_ternary_split(p):
    """Exact rank test for a 3-by-3 disjoint projective chart.

    On the nine-positive-root section, any affine row in the four raw
    bits has zero mixed differences. A single shared Boolean root
    feature would put both mixed-difference vectors in the same line.
    Allowing arbitrary signed roots makes the test necessary even if
    the section does not use the conventional positive representative.
    """
    roots = {pow(r,-2,p): r for r in range(1,(p+1)//2)}
    if len(roots) != 9:
        raise ValueError("nine distinct inverse squares required")
    triples = [(1,a,b) for a,b in combinations(sorted(set(roots)-{1}),2)]
    signs = [tuple(1-2*b for b in bits(9,s)) for s in range(0,512,2)]

    def residual(z):
        return tuple((z[3*i+j]-z[3*i]-z[j]+z[0]) % p for i,j in product((1,2),repeat=2))

    count = dict(triples=len(triples), ordered_grids=0, signed_labelings=0, collinear=0)
    for A,B in product(triples,repeat=2):
        ratio = tuple(b*pow(a,-1,p) % p for a,b in product(A,B))
        if len(set(ratio)) != 9:
            continue
        count["ordered_grids"] += 1
        r = tuple(roots[v] for v in ratio)
        inverse = tuple(pow(v,-1,p) for v in r)
        for s in signs:
            count["signed_labelings"] += 1
            l = residual(tuple(a*b for a,b in zip(r,s)))
            h = residual(tuple(a*b for a,b in zip(inverse,s)))
            count["collinear"] += int(collinear(l,h,p))
    return dict(prime=p, **count)


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("prime", type=int, choices=(17,19))
    mode = a.add_mutually_exclusive_group()
    mode.add_argument("--split-ratio", action="store_true")
    mode.add_argument("--ternary-split-census", action="store_true")
    args = a.parse_args()
    if args.split_ratio:
        print(json.dumps(search_split_ratio(args.prime)), flush=True)
    elif args.ternary_split_census:
        print(json.dumps(census_ternary_split(args.prime)), flush=True)
    else:
        for row in search(args.prime):
            print(json.dumps(row), flush=True)

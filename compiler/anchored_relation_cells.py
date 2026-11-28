"""Canonicalize a literal quadratic with one distinguished input coordinate.

Only permutations of the remaining coordinates are quotiented out. NOTs,
cut-origin changes and physical-feature equivalence are NOT silently added.
"""
from itertools import combinations,permutations,product,groupby


def canonical_anchored_cell(coefficients,anchor):
    q=tuple(coefficients);n=6
    if len(q)!=22 or any(type(v)is not int for v in q)or type(anchor)is not int or not 0<=anchor<n:
        raise ValueError('integer six-coordinate cell and distinguished input required')
    positions={ij:n+k for k,ij in enumerate(combinations(range(n),2))}
    ordered=sorted([i for i in range(n)if i!=anchor],key=lambda i:q[i]);groups=[tuple(v)for _,v in groupby(ordered,key=lambda i:q[i])]
    best=None;chosen=None
    # Lexicographic minimization puts unary coefficients first,so only
    # permutations within equal-unary groups need explicit enumeration.
    for pieces in product(*(permutations(group)for group in groups)):
        order=(anchor,*(i for group in pieces for i in group))
        candidate=(*(q[i]for i in order),*(q[positions[tuple(sorted((order[i],order[j])))]]for i,j in combinations(range(n),2)),q[-1])
        if best is None or candidate<best:best=candidate;chosen=order
    return best,chosen

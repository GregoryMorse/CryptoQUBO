"""Canonical two-enrichment spaces and exact transport of relaxed rank points.

No new QUBO variables are introduced by a search-space basis change. An
algebraic point remains only a necessary-geometry point until integer count
ranges and the complete carry identity are checked separately.
"""
from itertools import combinations
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def pairs(basis,directions):
    basis=tuple(basis);directions=tuple(directions)
    if (not 1 <= len(basis) <= 11 or len(BinarySpan(basis).basis)!=len(basis)
            or not 2 <= len(directions) <= 64
            or any(type(v) is not int or v<=0 or v.bit_count()%2 for v in (*basis,*directions))):
        raise ValueError('bounded independent even source and enrichment bank required')
    U=BinarySpan(basis);single={}
    for u in directions:
        r=U.reduce(u)[0]
        if r:single[r]=min(u,single.get(r,u))
    result={}
    for (a,u),(b,v) in combinations(sorted(single.items()),2):
        key=tuple(sorted((a,b,a^b)))
        candidate=tuple(sorted((u,v)))
        if key not in result or candidate<result[key]:result[key]=candidate
    return [dict(quotient_space_nonzero=list(k),directions=list(v)) for k,v in sorted(result.items())]


def transport(problem,factors):
    """Map physical outer products into a new U/E frame, with exact replay."""
    if not isinstance(factors,list) or len(factors)>13:
        raise ValueError('bounded literal physical rank factors required')
    p=problem['source'];n=p['width'];a,b=problem['rows'],problem['cols']
    U=BinarySpan(tuple(p['basis']));frame=BinarySpan((*p['basis'],*problem['even_basis']))
    word=0
    for f in factors:
        u,d=f['difference'],f['even_anchor_offset']
        if (any(type(v) is not int or not 0 <= v < 1 << n or v.bit_count()%2 for v in (u,d))
                or not u):
            raise ValueError('literal even physical directions required')
        rem,left=U.reduce(u)
        if rem:raise ValueError('transported difference is outside destination U')
        rem,right=frame.reduce(d)
        if rem:raise ValueError('transported anchor is outside destination even frame')
        right >>= a
        for i in range(a):
            if left >> i & 1:word^=right << (i*b)
    replay=0
    for i,col in enumerate(problem['columns']):
        if word >> i & 1:replay^=col
    if replay!=problem['target']:raise ValueError('transported rank point fails destination measurement')
    return word

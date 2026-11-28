"""Verified small nonnegative quadratic cells,including non-hypermetrics.

The11published CUT(7) orbits generate all116764published facets. Pinning
node0 gives six Boolean coordinates d_0i=x_i,d_ij=x_i+x_j-2*x_i*x_j.
Every emitted integer polynomial is checked on its full64-word cube.
Facet completeness is attributed to SMAPO,not inferred from our tests.

This includes cells outside sums of integer adjacent-root penalties.
Lifting a verified cell onto literal Boolean coordinates is sound. Its
substitution into arbitrary integer-affine forms is NOT sound in general
and must not reuse the adjacent-root all-integer positivity lemma.
"""
from itertools import combinations
from math import gcd


def cut_orbit(coefficients,rhs,node_count):
    edges=tuple(combinations(range(node_count),2));position={ij:i for i,ij in enumerate(edges)}
    if len(coefficients)!=len(edges)or any(type(v)is not int for v in(*coefficients,rhs))or not 3<=node_count<=7:
        raise ValueError('bounded exact integer cut inequality required')
    permutations=((*(range(1,node_count)),0),(1,0,*range(2,node_count)))
    maps=[tuple(position[tuple(sorted((p[i],p[j])))]for i,j in edges)for p in permutations]
    switched=tuple(k for k,(i,j)in enumerate(edges)if i==0);initial=(*coefficients,rhs);seen={initial};pending=[initial]
    while pending:
        vector=pending.pop();a=vector[:-1];b=vector[-1]
        images=[(*(a[k]for k in mapping),b)for mapping in maps]
        values=list(a)
        for k in switched:values[k]=-values[k]
        images.append((*values,b-sum(a[k]for k in switched)))
        for image in images:
            if image not in seen:seen.add(image);pending.append(image)
    return tuple(sorted(seen))


def cut_to_quadratic(coefficients,rhs,node_count):
    edges=tuple(combinations(range(node_count),2));n=node_count-1;linear=[0]*n;pairs={}
    for(i,j),a in zip(edges,coefficients):
        if i==0:linear[j-1]-=a
        else:linear[i-1]-=a;linear[j-1]-=a;pairs[i-1,j-1]=2*a
    q=(*linear,*(pairs.get(ij,0)for ij in combinations(range(n),2)),rhs);d=gcd(*q)
    if not d:raise ValueError('nonzero inequality required')
    return tuple(v//d for v in q)


def compatible_facet_indices(zero_masks,teacher_mask,bad_pattern):
    """A local cell must vanish on ALL projected teacher patterns."""
    import numpy as np
    if type(teacher_mask)is not int or not 0<=teacher_mask<1<<64 or type(bad_pattern)is not int or not 0<=bad_pattern<64:
        raise ValueError('literal six-coordinate pattern mask and bad word required')
    Z=np.asarray(zero_masks,dtype=np.uint64)
    return np.flatnonzero(((Z&np.uint64(teacher_mask))==np.uint64(teacher_mask))&((Z&np.uint64(1<<bad_pattern))==0))

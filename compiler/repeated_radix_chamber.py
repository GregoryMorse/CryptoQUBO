"""Lift a penalty from sorted equal-weight blocks without adding bits."""

from collections import defaultdict
from itertools import combinations, product
from math import comb

from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector


def decoder_blocks(leaf):
    """Index sets with *both* decoder weights equal, including singletons."""
    groups = defaultdict(list)
    for i,key in enumerate(zip(leaf['left_weights'], leaf['right_weights'], strict=True)):
        groups[key].append(i)
    return tuple(tuple(g) for g in groups.values())


def canonical(word, blocks):
    """Move the ones to the front of each block, preserving both residues."""
    return sum(1<<i for group in blocks for i in group[:sum(word>>j&1 for j in group)])


def chamber_words(blocks):
    choices = [[sum(1<<i for i in group[:k]) for k in range(len(group)+1)] for group in blocks]
    return (sum(t) for t in product(*choices))


def mirrored_quadratic_dimension(blocks):
    """Dimension over the reals for complement after in-block reversal."""
    n = sum(map(len,blocks))
    swaps = sum(len(g)//2 for g in blocks)
    fixed = n-2*swaps
    # Spin fields are anti-invariant (one per swap); spin couplings are
    # invariant (one per unordered edge orbit of the reversal).
    return 1+swaps+(comb(n,2)+comb(fixed,2)+swaps)//2


def lift_ordered_penalty(leaf, *, gap=1):
    """Prove positive noncanonical energy via a bound per adjacent swap.

    Requires nonnegative integer energy and the desired projection on the
    canonical assignments only. The returned proof describes the guard;
    it does not assert that this precondition is true for an input leaf.
    """
    blocks = decoder_blocks(leaf)
    n = leaf['variables']
    Q = leaf['coefficients']
    if type(gap) is not int or gap<1 or any(type(q) is not int for q in Q) or sum(map(len,blocks))!=n:
        raise ValueError('bounded exact integer penalty and full decoder required')
    c,h,p = _zero_auxiliary_terms(Q,n)
    view = lambda i,j:p.get((min(i,j),max(i,j)),0)
    add_h = list(h)
    add_p = dict(p)
    guards = []
    for axes in blocks:
        if len(axes)<2:
            continue
        # Adjacent sorting swap 01 -> 10. Its energy increment is affine
        # in all other bits. Sum positive coefficients for an exact bound
        # independently for each affine derivative.
        bounds = [h[i]-h[j]+sum(max(0,view(i,k)-view(j,k)) for k in range(n) if k not in (i,j))
                  for i,j in zip(axes,axes[1:])]
        guard = max(gap,gap+max(bounds))
        for j,i in enumerate(axes):
            add_h[i] += j*guard
        for ij in combinations(axes,2):
            add_p[ij] = add_p.get(ij,0)-guard
        guards.append(dict(axes=axes,guard=guard,adjacent_sort_energy_upper_bounds=bounds))
    out = dict(leaf,coefficients=_zero_auxiliary_vector(c,add_h,add_p))
    out.pop('verification',None)
    out.pop('metrics',None)
    return out,guards

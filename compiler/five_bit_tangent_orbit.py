"""Solver-free mod-32 inverse orbit for two shared-anchor XOR slope bits."""

from collections import defaultdict
from itertools import product

from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import restrict_coefficients


# The four slope slots are polarity-balanced by complementing 0 and 3.
_DIGIT_GAUGE = (0, 3)

# Field-neutral integer refit of the guarded eight-port truth table, with
# u0 already complemented. Kept as an exact technology cell, not a solve.
_COMPACT_Q4 = (2,1,4,3,0,1,1,3,
    2,2,-4,-1,-2,-2,1,2,-4,-1,-1,-2,2,-4,-4,2,-4,-2,3,3,3,-3,0,3,0,0,-4,0,0)


def orbit_layout(*, complement_b=False, complement_c=False):
    """Return Q and phase readouts on (a,b,c,u0,u1,u2,u3,p,q,t2,t3,t4).

    The inverse slope is X^-2 = 1+8*d (mod 32), with d from the
    two XORs of a with b,c (after their indicated complements).
    The left high phase is T, the right one is -T-8*F.  Both are affine.
    """
    if type(complement_b) is not bool or type(complement_c) is not bool:
        raise ValueError('literal complements must be Boolean')
    width = 12
    linear = [5, *([0]*(width-1))]
    pairs = defaultdict(int)
    for d in range(4):
        s, t = 1-2*(d & 1), 1-2*(d >> 1)
        j = 3+d
        # Exact slot switch: the coefficient of u_d is zero iff both
        # addressed XORs match. Otherwise its sign fixes u_d=a.
        linear[j] = 1-(s+t)//2
        pairs[0,j] = -2
        pairs[1,j], pairs[2,j] = s,t
    # The second low digit only sees d modulo 2.
    linear[7] = 1
    pairs[0,7],pairs[1,7],pairs[0,8],pairs[1,8] = -1,-1,-1,1
    masks = {i+3 for i in _DIGIT_GAUGE}
    if complement_b:
        masks.add(1)
    if complement_c:
        masks.add(2)
    aliases = tuple((i,int(i in masks),-1 if i in masks else 1) for i in range(width))
    penalty = restrict_coefficients(_zero_auxiliary_vector(0,linear,pairs), aliases, width)

    def recode(weights):
        return sum(weights[i] for i in masks), tuple(-w if i in masks else w for i,w in enumerate(weights))

    return dict(coefficients=tuple(penalty),
                phase=recode((-4,0,0,1,1,1,1,2,-2,4,8,16)),
                correction=recode((-8,0,0,0,1,2,3,2,0,0,0,0)))


def orbit_words(a, b, c, *, complement_b=False, complement_c=False):
    """Yield all 32 zero orbit words as nine-bit words (without a,b,c)."""
    if (any(v not in (0,1) for v in (a,b,c)) or type(complement_b) is not bool
            or type(complement_c) is not bool):
        raise ValueError('expected literal selector inputs')
    a,b,c = int(a),int(b),int(c)
    d0, d1 = a^b^complement_b, a^c^complement_c
    d = d0+2*d1
    for z,w,tail in product((0,1),(0,1),range(8)):
        u = (15*a & ~(1<<d)) | (z<<d)
        p,q = (w,a) if d0 else (a,w)
        yield (u ^ 9) | (p<<4) | (q<<5) | (tail<<6)


def compact_orbit_layout(*, complement_b=False, complement_c=False, complement_majority=False):
    """Seven orbit digits when (a,b,c) already have a majority port.

    Coordinate order is (a,b,c,majority,u0,u1,u2,u3,t2,t3,t4).
    An on-chart four-state relation fixes the nonselected coordinate in
    one parity block and makes the opposite parity block an equal pair.
    A local majority guard makes the penalty globally nonnegative.
    """
    if any(type(x) is not bool for x in (complement_b,complement_c,complement_majority)):
        raise ValueError('literal complements must be Boolean')
    width = 11
    # Spin numerator 8 + sum J s_i s_j; divide by four for the unguarded
    # energy. Even block is (u0,u2), odd block is (u1,u3).
    pairs = {(4,6):-2,(5,7):-2}
    for j,weights in enumerate(((1,1,4,-4),(-3,-1,0,4),(-3,-3,-4,4),(1,3,0,-4)),4):
        for i,w in enumerate(weights):
            pairs[i,j] = w
    c = (8+sum(pairs.values()))//4
    h = [-sum(q for ij,q in pairs.items() if i in ij)//2 for i in range(width)]
    # Exhaustive off-promise check: 3*majority guard is sufficient. Some
    # off-promise zeros are harmless; the certified parent excludes them.
    h[3] += 9
    for i in range(3):
        pairs[i,3] = -6
        for j in range(i+1,3):
            pairs[i,j] = 3
    masks = {4}
    masks.update(i for i,f in enumerate((complement_b,complement_c,complement_majority),1) if f)
    aliases = tuple((i,int(i in masks),-1 if i in masks else 1) for i in range(width))
    q = restrict_coefficients(_zero_auxiliary_vector(c,h,pairs),aliases,width)
    off,h8,j8 = _zero_auxiliary_terms(_COMPACT_Q4,8)
    a8 = tuple((i,0,1) if i==4 else alias for i,alias in enumerate(aliases))
    better = restrict_coefficients(_zero_auxiliary_vector(off,[*h8,0,0,0],j8),a8,width)
    q = min((q,better),key=lambda c: (max(map(abs,c)),sum(bool(x) for x in c),sum(map(abs,c))))

    def recode(weights):
        return sum(weights[i] for i in masks), tuple(-w if i in masks else w for i,w in enumerate(weights))

    return dict(coefficients=tuple(q),
                phase=recode((-4,0,0,0,1,1,1,1,4,8,16)),
                correction=recode((-6,0,0,0,0,1,2,3,0,0,0)))


def compact_orbit_words(a,b,c,*,complement_b=False, complement_c=False):
    """All phases for the guarded layout at a valid majority assignment."""
    a,b,c = int(a),int(b),int(c)
    d = (a^b^complement_b)+2*(a^c^complement_c)
    for x,y,tail in product((0,1),(0,1),range(8)):
        u = (x<<d) | (a<<(d^2)) | (y<<(d^1)) | (y<<(d^3))
        yield (u^1) | (tail<<4)

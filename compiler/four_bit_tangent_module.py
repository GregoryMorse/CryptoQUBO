"""Exact Z/16Z bit-plane basis for a four-bit dyadic lift."""

from compiler.current_care_technology import pack
from compiler.three_bit_tangent_module import Mod8Basis
from sat_qubo.modular_cache import _zero_auxiliary_vector

ZERO16=(0,0,0,0)


def add16(x,y):
    a,b,c,d=x; e,f,g,h=y
    k=a&e
    l=(b&f)|((b^f)&k)
    m=(c&g)|((c^g)&l)
    return a^e,b^f^k,c^g^l,d^h^m


def neg16(x):
    a,b,c,d=x
    return a,b^a,c^(a|b),d^(a|b|c)


def planes16(x):return tuple(pack(x>>i&1) for i in range(4))


class Mod16Basis(Mod8Basis):
    _width=4
    _add=staticmethod(add16)
    _neg=staticmethod(neg16)


def controlled_xor_orbit_qubo(*,complement=False):
    """Primitive on (a,b,t,q,z): q=ab and z=t*(a XOR b XOR complement)."""
    if type(complement) is not bool:raise ValueError('Boolean complement required')
    # For any integer t, choose(t,2) is a nonnegative integer with
    # precisely two zeros. Both linear residuals are evaluated in Z.
    const=0;linear=[0]*5;pairs={};sign=1-2*int(complement)
    for c,v in ((0,(1,1,0,-2,0)),(int(complement),(sign,sign,1,-2*sign,-2))):
        const+=c*(c-1)//2
        for i,a in enumerate(v):
            linear[i]+=a*(a+2*c-1)//2
            for j in range(i+1,len(v)):
                pairs[i,j]=pairs.get((i,j),0)+a*v[j]
    return _zero_auxiliary_vector(const,linear,pairs)


def selected_low_orbit_qubo(*, complement=False):
    """One extra low digit for the mod-16 orbit, on (a,b,u,v).

    With b'=b XOR complement, select u=a at a=b', or v=a otherwise.
    The other digit is free; all four parent assignments have two zeros.
    """
    if type(complement) is not bool:
        raise ValueError('Boolean complement required')
    flip = int(complement)
    sign = 1 - 2*flip
    return _zero_auxiliary_vector(0, [1, 0, 1-flip, flip], {
        (0, 2): -1, (0, 3): -1, (1, 2): -sign, (1, 3): sign,
    })


def selected_low_orbit_words(a, b, *, complement=False):
    """Encode all 16 orbit phases as five Boolean digits (u,v,t1,t2,t3).

    Write T=u+v+2t1+4t2+8t3 and chi=a XOR b XOR complement.
    On the gadget zeros, u-a = chi*T (mod 2). Therefore the two
    decoder shifts in units of M are T and -T+8(u-a) modulo 16.
    """
    if a not in (0, 1) or b not in (0, 1) or type(complement) is not bool:
        raise ValueError('literal selector bits required')
    a, b = int(a), int(b)
    chi = a ^ b ^ complement
    for t in range(16):
        free = (t-a) % 16
        u, v = (free & 1, a) if chi else (a, free & 1)
        yield u | (v << 1) | ((free >> 1) << 2)

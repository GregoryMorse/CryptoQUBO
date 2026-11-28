"""Exact bitplane arithmetic and elimination over Z/32Z."""

from compiler.current_care_technology import pack
from compiler.three_bit_tangent_module import Mod8Basis


ZERO32 = (0,)*5


def add32(a,b):
    c = 0
    out = []
    for u,v in zip(a,b):
        p = u^v
        out.append(p^c)
        c = (u&v)|(p&c)
    return tuple(out)


def neg32(a):
    bits = 0
    out = []
    for v in a:
        out.append(v^bits)
        bits |= v
    return tuple(out)


def planes32(words):
    return tuple(pack(words>>i&1) for i in range(5))


class Mod32Basis(Mod8Basis):
    _width = 5
    _add = staticmethod(add32)
    _neg = staticmethod(neg32)

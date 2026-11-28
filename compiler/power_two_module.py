"""Exact bounded interpolation over Z/(2^k) on complete Boolean care sets."""

from compiler.current_care_technology import pack
from compiler.three_bit_tangent_module import Mod8Basis


def add_word(a,b):
    carry=0;w=[]
    for x,y in zip(a,b):
        d=x^y;w.append(d^carry);carry=(x&y)|(d&carry)
    return tuple(w)


def negate_word(a):
    carry=0;w=[]
    for x in a:w.append(x^carry);carry|=x
    return tuple(w)


def encode(v,bits):return tuple(pack(v>>i&1) for i in range(bits))


class PowerTwoModule(Mod8Basis):
    _add=staticmethod(add_word)
    _neg=staticmethod(negate_word)

    def __init__(self,bits):
        if type(bits) is not int or not 1<=bits<=14:raise ValueError('bounded binary digit count required')
        self._width=bits
        super().__init__()

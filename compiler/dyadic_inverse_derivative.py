"""Exact small dyadic derivative identities, not a multiplication compiler.

For 2*s >= r, (y+2**s)^(-1) = x-2**s*x*x (mod 2**r),
where x*y=1. This local identity does not make its binary inputs free
in a QUBO chart. Callers must charge their actual coordinate interfaces.
"""


def inverse_after_step(inverse, shift, exponent):
    if (type(inverse) is not int or type(shift) is not int
            or type(exponent) is not int or not 2 <= exponent <= 4096
            or not 1 <= shift < exponent or 2*shift < exponent
            or inverse % 2 != 1 or not 0 < inverse < 1 << exponent):
        raise ValueError('normalized odd inverse and second-order-vanishing dyadic step required')
    return (inverse-(1 << shift)*inverse*inverse) % (1 << exponent)


def odd_square_mod64(value):
    """Four Boolean coordinates and one MAJ3 suffice for THIS six-bit value.

    In particular bit5(-x*x) = 1 XOR bit4(x) XOR MAJ(bit1..3(x)).
    This is a finite local identity, not a bounded-cell all-width recurrence.
    """
    if type(value) is not int or value % 2 != 1:
        raise ValueError('odd integer required')
    a, b, c, d = ((value >> bit) & 1 for bit in (1, 2, 3, 4))
    majority = int(a+b+c >= 2)
    return (1+8*(a ^ b)+16*(b ^ c)+32*(d ^ majority)) % 64


def negative_odd_square_bit5(value):
    if type(value) is not int or value % 2 != 1:
        raise ValueError('odd integer required')
    a, b, c, d = ((value >> bit) & 1 for bit in (1, 2, 3, 4))
    return 1 ^ d ^ int(a+b+c >= 2)


def row_signature_degrees(words, variables):
    """Independently test a row-XOR signature against every degree<=2 column."""
    if (not 1 <= variables <= 44 or not 1 <= len(words) <= 64
            or len(set(words)) != len(words)
            or any(type(w) is not int or not 0 <= w < 1 << variables for w in words)):
        raise ValueError('distinct bounded physical words required')
    linear = [sum(w >> i & 1 for w in words) & 1 for i in range(variables)]
    quadratic = [[i, j] for i in range(variables) for j in range(i+1, variables)
                 if sum((w >> i & 1)*(w >> j & 1) for w in words) & 1]
    return dict(constant_parity=len(words) & 1, linear_parities=linear,
                nonzero_quadratic_parity_pairs=quadratic,
                annihilates_every_degree_at_most_two_column=(
                    len(words) % 2 == 0 and not any(linear) and not quadratic))

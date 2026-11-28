"""Independent small exact controls for the two external packet notes.

This does not import or execute their code, prove their full theorem, or
claim an improvement in factoring/QUBO complexity. Polynomial coefficients
are checked, not just a few evaluation points.
"""
from itertools import product
from math import prod
from pathlib import Path
import argparse
import json


SOURCES = [
    'https://github.com/1337isnot1337/integer-factoring/blob/main/research/interval-packet-circuits.md',
    'https://github.com/1337isnot1337/integer-factoring/blob/main/research/bilinear-pole-packets.md',
]


def multiply(a, b):
    result = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i+j] += x*y
    return result


def dense_roots(roots):
    result = [1]
    for root in roots:
        result = multiply(result, [-root, 1])
    return result


def packet_roots(roots, precision):
    """Equation (2): keep elementary degrees below the bit precision."""
    result = [1]
    for parity in (0, 1):
        shifted = [(r-parity)//2 for r in roots if r % 2 == parity]
        m = len(shifted)
        elementary = [1] + [0]*min(m, precision-1)
        for r in shifted:
            for j in reversed(range(1, len(elementary))):
                elementary[j] += r*elementary[j-1]
        block = [0]*(m+1)
        for j, e in enumerate(elementary):
            power = dense_roots([parity]*(m-j))
            for k, coefficient in enumerate(power):
                block[k] += (-2)**j * e * coefficient
        result = multiply(result, block)
    return [x % (1 << precision) for x in result]


def v2(value):
    if not value:
        raise ValueError('the negative control must have no true root')
    return (abs(value) & -abs(value)).bit_length()-1


def run():
    checks = 0
    # Signed bilinear controls include empty boxes and repeated roots.
    for coefficients in ((1, 0, 0, 0), (-1, 2, -3, 1), (2, -1, 1, -4), (0, 1, 1, 0)):
        a, b, c, d = coefficients
        for u, v in ((0, 0), (1, 3), (3, 4), (4, 4)):
            roots = [a*x*y+b*x+c*y+d for x, y in product(range(u), range(v))]
            expected = dense_roots(roots)
            for precision in range(1, 9):
                assert packet_roots(roots, precision) == [x % (1 << precision) for x in expected]
                checks += 1
    # Every integer query vanishes mod 2**16 on this 8x8 box, although
    # it contains no pair with product 83. This is NOT a flaw in the note:
    # its singular-normalization warning explicitly explains the problem.
    roots = [u*v for u, v in product(range(1, 9), repeat=2)]
    query = 83
    valuation = sum(v2(query-r) for r in roots)
    assert query not in roots and prod(query-r for r in roots) % 128 == 0
    assert all(prod(z-r for r in roots) % (1 << 16) == 0 for z in range(128))
    return dict(
        format='cryptoqubo.external-packet-transfer-sanity.v1', sources=SOURCES,
        independent_full_coefficient_controls=checks, controls_passed=True,
        false_positive=dict(intervals='[1,9) x [1,9)', query=query, precision_bits=7,
                            exact_factor_pairs=0, modular_product=0, exact_product_valuation=valuation),
        functional_saturation=dict(queries_checked=128, modulus=65536, all_products_zero=True,
                                   NOT_a_polynomial_identity_claim=True),
        assessment='Valid small packet identities; raw modular product zero is not an exact factor witness. Arithmetic-node counts are not Boolean/QUBO variable counts.',
        compact_modular_inverse_leaf_or_linear_QUBO_compiler_obtained=False,
        external_code_executed=False, catalog_mutated=False)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    result = run()
    if args.output.exists():
        raise ValueError('fresh packet assessment receipt required')
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2)+'\n', encoding='utf-8')
    print(json.dumps(result), flush=True)

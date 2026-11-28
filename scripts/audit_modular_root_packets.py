"""Independent small exact controls for the linked modular packet identities.

This deliberately enumerates SMALL root multisets to audit the algebra and
false-positive issue. It is not their fast large-interval generator and is
not a QUBO constructor. No third-party code is downloaded or executed.
"""
from pathlib import Path
import argparse
import json
from math import prod

SOURCES = [
    'https://github.com/1337isnot1337/integer-factoring/blob/main/research/interval-packet-circuits.md',
    'https://github.com/1337isnot1337/integer-factoring/blob/main/research/bilinear-pole-packets.md']


def multiply(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            out[i+j] += u*v
    return out


def polynomial_product(roots):
    out = [1]
    for root in roots:
        out = multiply(out, [-root, 1])
    return out


def packet_polynomial(roots, precision):
    if type(precision) is not int or not 1 <= precision <= 16 or len(roots) > 64:
        raise ValueError('small exact audit only')
    result = [1]
    for parity in (0, 1):
        values = [(v-parity)//2 for v in roots if v % 2 == parity]
        m = len(values)
        J = min(m, precision-1)
        elementary = [1]+[0]*J
        for v in values:
            for j in reversed(range(1, J+1)):
                elementary[j] += v*elementary[j-1]
        powers = [[1]]
        for _ in range(m):
            powers.append(multiply(powers[-1], [-parity, 1]))
        packet = [0]*(m+1)
        for j in range(J+1):
            for i, coefficient in enumerate(powers[m-j]):
                packet[i] += (-2)**j*elementary[j]*coefficient
        result = multiply(result, packet)
    return [v % (1 << precision) for v in result]


def extension_product(number, height=16, precision=32, shift=16):
    """Evaluate at Z=N+2^shift*w,w^2+w+1=0,with exact ring pairs."""
    modulus = 1 << precision
    a, b = 1, 0
    for u in range(1, height+1):
        for v in range(1, height+1):
            c, d = number-u*v, 1 << shift
            a, b = (a*c-b*d) % modulus, (a*d+b*c-b*d) % modulus
    return a, b


def run():
    controls = 0
    # Includes signed bilinear images,multiplicities,and both parity packets.
    for A, B, C, D in ((1, 0, 0, 0), (-1, 2, -3, 1), (2, 1, 1, -4), (0, 0, 0, 3)):
        for size in range(1, 7):
            roots = [A*u*v+B*u+C*v+D for u in range(size) for v in range(1, size+1)]
            dense = polynomial_product(roots)
            for precision in range(1, 9):
                if packet_polynomial(roots, precision) != [v % (1 << precision) for v in dense]:
                    raise ValueError('packet truncation failed exact coefficient comparison')
                controls += 1
    cases = []
    for N in (225, 289):
        count = sum(u*v == N for u in range(1, 17) for v in range(1, 17))
        residue = extension_product(N)
        if residue != (0, 0):
            raise ValueError('reviewed singular-normalization control changed')
        cases.append(dict(N=N, interval=[1, 17], exact_ordered_factor_pairs=count,
            precision=32, argument='N+2^16*w,w^2+w+1=0', modular_product=list(residue)))
    if [c['exact_ordered_factor_pairs'] for c in cases] != [1, 0]:
        raise ValueError('independent factor-count controls changed')
    # A whole interval can be identically zero on integer inputs at low precision:
    # every2p consecutive factors contain at leastp even factors.
    interval_saturation = all(prod(x-a for a in range(64)) % (1 << 32) == 0 for x in range(64, 96))
    if not interval_saturation:
        raise ValueError('integer-point saturation control changed')
    return dict(status='independent_modular_packet_transfer_audit_passed', sources=SOURCES,
        exact_small_dense_coefficient_comparisons=controls, singular_controls=cases,
        length64_interval_saturates_integer_point_zero_test_at_precision32=interval_saturation,
        construction_reused='parity grouping makes omitted coefficients explicitly divisible by2^precision',
        arithmetic_nodes_are_NOT_Boolean_or_QUBO_variable_counts=True,
        nonunit_normalization_or_exact_relational_witness_still_required=True,
        no_new_inverse_leaf_or_factoring_algorithm_claimed=True,
        catalog_mutated=False)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    if a.output.exists():
        raise ValueError('fresh audit receipt required')
    value = run()
    from scripts.polish_streaming_fixed_leaf import atomic_json
    atomic_json(a.output, value)
    print(json.dumps(value, indent=2))

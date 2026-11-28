"""Independent small coefficient checks of the linked modular-packet identity.

This checks the mathematics by literal small products, not the external
implementation or its complete generation/complexity claims. No downloaded
code is executed. Arithmetic nodes must not be counted as Boolean cells.
"""
from pathlib import Path
import argparse
import json
import math
import random


def multiply(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def power(a, n):
    result = [1]
    while n:
        if n & 1:
            result = multiply(result, a)
        a = multiply(a, a)
        n >>= 1
    return result


def dense_product(roots):
    out = [1]
    for root in roots:
        out = multiply(out, [-root, 1])
    return out


def packet_product(roots, precision):
    out = [1]
    for residue in (0, 1):
        values = [(root-residue)//2 for root in roots if root % 2 == residue]
        if not values:
            continue
        degree = min(len(values), precision-1)
        elementary = [1]+[0]*degree
        for value in values:
            for j in range(degree, 0, -1):
                elementary[j] += value*elementary[j-1]
        packet = [0]*(degree+1)
        for j, e in enumerate(elementary):
            term = power([-residue, 1], degree-j)
            for i, coefficient in enumerate(term):
                packet[i] += (-2)**j*e*coefficient
        out = multiply(out, multiply(power([-residue, 1], len(values)-degree), packet))
    return [v % (1 << precision) for v in out]


def run():
    rng = random.Random(2040)
    cases = 0
    for precision in range(1, 9):
        for _ in range(32):
            lower = rng.randrange(-8, 8)
            interval = list(range(lower, lower+rng.randrange(8)))
            A, B, C, D = [rng.randrange(-3, 4) for _ in range(4)]
            ul, vl = rng.randrange(4), rng.randrange(4)
            roots = [A*u*v+B*u+C*v+D for u in range(ul, ul+rng.randrange(5))
                     for v in range(vl, vl+3)]
            for values in (interval, roots):
                expected = [v % (1 << precision) for v in dense_product(values)]
                assert packet_product(values, precision) == expected
                cases += 1
    H = 16
    false_positive_controls = []
    for N in (289, 225):
        differences = [N-u*v for u in range(1, H+1) for v in range(1, H+1)]
        false_positive_controls.append(dict(N=N, exact_factor_pairs=differences.count(0),
            raw_product_mod_2_to_32=math.prod(differences) % (1 << 32)))
    assert [r['exact_factor_pairs'] for r in false_positive_controls] == [0, 1]
    assert all(r['raw_product_mod_2_to_32'] == 0 for r in false_positive_controls)
    return dict(coefficient_comparisons_passed=cases, precisions=list(range(1, 9)),
        external_code_executed=False, external_generator_independently_audited=False,
        false_positive_controls=false_positive_controls,
        interval_saturation='Any2p consecutive integer factors have at leastp even factors,so their product is0mod2^p at every integer evaluation.',
        assessment='Useful arithmetic precision/packet compression; NOT a Boolean/QUBO-size bound or factor-membership filter. Singular normalization remains open in the source.',
        sources=[
          'https://github.com/1337isnot1337/integer-factoring/blob/main/research/interval-packet-circuits.md',
          'https://github.com/1337isnot1337/integer-factoring/blob/main/research/bilinear-pole-packets.md'])


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    if args.output.exists():
        raise ValueError('fresh independent receipt required')
    receipt = run()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps(receipt))

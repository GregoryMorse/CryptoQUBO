#!/usr/bin/env python3
"""Small parent-digit radix grammar with proven coverage, NOT QUBO feasibility.

Extend balanced base-3/5/7 parents with two interval ports, then exactly gauge
the affine negation center to a zero-offset interface. This is a targeted
finite decoder family; feasibility is tested separately over every cube word.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.probe_balanced_prime_power_leaves import balanced_interval_extension,negation_offset
from scripts.polish_streaming_fixed_leaf import atomic_json,side_residues


def centered_interval_decoder(modulus,base,exponent,*,maximum_side_bits=8):
    if (modulus % 2 == 0 or not 3 <= modulus <= 512
        or not isinstance(maximum_side_bits,int) or not 1 <= maximum_side_bits <= 10):
        raise ValueError('finite odd-modulus decoder grammar required')
    original = tuple(w for w in balanced_interval_extension(base,exponent,modulus) if w % modulus)
    if len(original) > maximum_side_bits:
        raise ValueError('targeted grammar exceeds its explicit side-port cap')
    offset = negation_offset(original,modulus)
    values = side_residues(original,modulus)
    if set(map(int,values)) != set(range(modulus)):
        raise AssertionError('interval coverage theorem failed independent enumeration')
    zero = min((word for word,value in enumerate(values) if (int(value)+offset) % modulus == 0),
               key=lambda word:(word.bit_count(),word))
    gauged = tuple((-w if zero >> i & 1 else w) % modulus for i,w in enumerate(original))
    basis = tuple(sorted(gauged))
    if sum(basis) % modulus or set(map(int,side_residues(basis,modulus))) != set(range(modulus)):
        raise AssertionError('zero-offset negation gauge changed coverage or centering')
    return dict(format='cryptoqubo.free-radix-decoder.v1',mode='product',modulus=modulus,target=1,
        left_basis=basis,right_basis=basis,auxiliary_bits=0,
        origin_family=dict(base=base,exponent=exponent,original_weights=original,
            affine_negation_offset=offset,zero_word=zero,port_order_canonicalized=True),
        decoder_coverage_proved=True,quadratic_feasibility_proved=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-directory',type=Path,required=True)
    parser.add_argument('--manifest',type=Path,required=True)
    args = parser.parse_args()
    jobs=[]
    seen=set()
    for p in (59,71,83,97):
        for base,exponent in ((3,3),(5,2),(7,2)):
            decoder=centered_interval_decoder(p,base,exponent)
            key=(p,tuple(decoder['left_basis']))
            if key in seen:
                continue
            seen.add(key)
            name=f'inverse{p}_interval_base{base}_e{exponent}'
            source=args.output_directory/f'{name}_decoder.json'
            output=args.output_directory/f'{name}_streamed_chart_lp.json'
            atomic_json(source,decoder)
            jobs.append(dict(name=name,threads=1,args=['scripts/probe_streaming_chart_benders.py',
                '--decoder',str(source).replace('\\','/'),'--zero-field','--exact-circuit-rays',
                '--iterations','96','--max-seconds','60','--output',str(output).replace('\\','/')]))
    atomic_json(args.manifest,dict(output_directory=str(args.output_directory).replace('\\','/'),jobs=jobs,
        scope='three coverage-proved parent-digit grammars per target; quadratic feasibility not assumed'))


if __name__ == '__main__':
    main()

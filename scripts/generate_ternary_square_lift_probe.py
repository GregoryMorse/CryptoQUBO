#!/usr/bin/env python3
"""Test an actual 27-square parent's compact ternary lift to 81.

Radix coverage is proven by direct finite enumeration. Separator inheritance
is NOT assumed. A successful test would be one new leaf, not an all-width
linear compiler. The dense solve opts in to fifteen original variables and
still limits lifted integer verification to sixteen total variables.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from scripts.construct_leaf_gap_tree import subset_residues
from scripts.generate_catalog_square_extensions import catalog_square_sources
from scripts.polish_streaming_fixed_leaf import atomic_json


def ternary_lift_pairs():
    p = 81
    ternary = (1,1,3,3,9,9,27,27)
    binary_endpoint = (1,2,4,8,16,32,17)
    outputs = ((1,3,3,6,15,27,27),(1,3,3,6,15,27,54),(1,3,3,9,9,27,27))
    qr = {x*x % p for x in range(p)}
    records = []
    for left in (binary_endpoint,ternary):
        if subset_residues(left,p) != set(range(p)):
            raise AssertionError('input does not cover all residues')
        for right in outputs:
            if not qr <= subset_residues(right,p):
                raise AssertionError('output misses a quadratic residue')
            records.append({'input_basis':left,'output_basis':right,
                            'radix_variables':len(left)+len(right),
                            'true_input_parent': left[:6] == (1,1,3,3,9,9),
                            'true_output_parent': right[:5] == (1,3,3,6,15)})
    return {'modulus':p,'exhaustive':False,'scope':'finite coverage-audited 27-to-81 square lift',
            'information_width_of_square_output':(len(qr)-1).bit_length(),
            'records':records}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-directory',type=Path,required=True)
    args = parser.parse_args()
    args.output_directory.mkdir(parents=True,exist_ok=True)
    source = next(source for source in catalog_square_sources() if source['modulus']==27)
    atomic_json(args.output_directory/'square27_parent.json',source)
    atomic_json(args.output_directory/'square81_lift_pairs.json',ternary_lift_pairs())


if __name__ == '__main__':
    main()

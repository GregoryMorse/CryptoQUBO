#!/usr/bin/env python3
"""Exact bounded-memory audit of aux-free affine modular unit leaves.

Offsets are part of the decoder and must never be dropped for legacy-cache
promotion. This independent oracle enumerates all raw words in small chunks.
It accepts a complete unit interface, not just observed valid minterms.
"""
from __future__ import annotations

import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from scripts.polish_streaming_fixed_leaf import side_residues,separate


def verify_affine_leaf(record,*,maximum_width=20):
    if (record.get('status') != 'sat' or record.get('mode','product') != 'product'
        or record.get('auxiliary_bits',0) != 0):
        raise ValueError('affine audit requires a SAT aux-free product certificate')
    scalar = [record['modulus'],record['target'],record.get('left_offset',0),record.get('right_offset',0)]
    if any(int(value) != value for value in scalar):
        raise ValueError('integer modulus, target and affine offsets required')
    p,target,lo,ro = map(int,scalar)
    if p < 2 or math.gcd(target,p) != 1:
        raise ValueError('a unit target at a valid modulus required')
    bases = [record['left_basis'],record['right_basis']]
    if any(int(value) != value or not 0 < value <= p for basis in bases for value in basis):
        raise ValueError('safe positive canonical integer radix weights required')
    width = sum(map(len,bases))
    coefficients = record['coefficients']
    if (maximum_width not in (20,24) or width > maximum_width or len(coefficients) != width*(width+1)//2+1
        or any(int(value) != value for value in coefficients)
        or max(map(abs,coefficients),default=0) > 10**9):
        raise ValueError('affine audit exceeds its explicit width budget or exact integer coefficient limits')
    left = (side_residues(bases[0],p)+lo) % p
    right = (side_residues(bases[1],p)+ro) % p
    required = {x for x in range(p) if math.gcd(x,p) == 1}
    if not required <= set(map(int,left)) or not required <= set(map(int,right)):
        raise ValueError('affine radices omit required unit residues')
    bad,audit = separate(tuple(map(int,coefficients)),left,right,p,target % p,exact=True)
    if bad or audit['status'] != 'verified' or audit['covered_semantics'] != len(required):
        raise ValueError('affine certificate failed full-cube integer or semantic coverage audit')
    audit['assignments'] = 1 << width
    return audit

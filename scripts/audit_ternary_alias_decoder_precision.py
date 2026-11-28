#!/usr/bin/env python3
"""Exact modulo9/integer-span audit of the22-zero ANY-trit-alias chart."""
from pathlib import Path
import argparse
import sys
import numpy as np
import sympy as sp

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.ternary_radix_qubo import ternary_alias_reuse_zero_bits
from scripts.probe_centered_prime_square_labels import affine_solutions
from scripts.polish_streaming_fixed_leaf import atomic_json


def audit():
    bits=np.asarray(ternary_alias_reuse_zero_bits(),dtype=np.int64)
    a,b,c,d,e=bits[:,:5].T;target=(1-2*a)*(b+c-1)*(d+e-1)
    matrix=np.column_stack((np.ones(len(bits),dtype=np.int64),bits))
    lows=list(affine_solutions(matrix,target,3));lifted=[]
    for low in lows:
        for delta in affine_solutions(matrix,(target-matrix@low)//3,3):
            high=low+3*delta
            if np.any((matrix@high-target)%9):raise AssertionError('mod9 decoder lift failed exact audit')
            lifted.append(high.tolist())
    rank=sp.Matrix(matrix.tolist()).rank();augmented=sp.Matrix(np.column_stack((matrix,target)).tolist()).rank()
    return dict(format='cryptoqubo.alias-cell-decoder-precision.v1',status='complete',zero_words=len(bits),
        mod3_decoder_count=len(lows),mod9_decoder_count=len(lifted),mod9_decoders=lifted,
        rational_feature_rank=rank,rational_augmented_rank=augmented,
        exact_integer_decoder_possible=(rank==augmented),
        scope='Affine decoder on all22 zeros of the fixed verified cell; does not exclude different cells or alias selections',
        uniform_recurrence_proved=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();result=audit();atomic_json(args.output,result);print(result)

#!/usr/bin/env python3
"""Copy-aware lex polish and independent audit of a verified243 state shear."""
import argparse
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.ternary_radix_qubo import TERNARY243_MERGED_CORRECTION_CELL as Q,TERNARY243_MERGED_CORRECTION_DECODER as D
from scripts.rechart_ternary243_state_window import RechartedWindow
from scripts.polish_ternary243_parent_portfolio import polish,full_leaf_score
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.wrap_affine_unit_leaf import exact_sparse_affine_audit


def refine(source,output,seconds=8):
    import gurobipy as gp
    if not 0<seconds<=15:
        raise ValueError('bounded finite polish required')
    data=json.loads(source.read_text());old=data['best_certificate'];q=tuple(old['cell_coefficients'])
    winner=next(row for row in data['windows'] if tuple(row.get('coefficients',()))==q)
    shear=tuple(winner['integer_shear']);window=RechartedWindow(Q,D,integer_shear=shear)
    audit=window.verify(q,retain_seed=False)
    if audit is None:
        raise AssertionError('source cell failed independent verification')
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        q,record=polish(q,None,env,seconds,geometry=(window.matrix,window.valid,
            audit['raw_zero_words'],lambda candidate:window.verify(candidate,retain_seed=False)))
    leaf=window.compile(q,retain_seed=False)
    leaf['integer_shear']=shear;leaf['coefficient_polish']=record
    leaf['discovery_certificate']=str(source)
    leaf['verification']=exact_sparse_affine_audit(leaf,maximum_width=24)
    if leaf['verification']['all_zero_words']!=leaf['expected_raw_zero_words']:
        raise AssertionError('independent8388608-word audit disagrees with rechart composition')
    atomic_json(output,leaf)
    return leaf


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,required=True);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--seconds',type=float,default=8)
    args=parser.parse_args();row=refine(args.source,args.output,args.seconds)
    print({key:row[key] for key in ('modulus','variables','max_abs_coefficient','nonzero_coefficients','coefficient_l1')})

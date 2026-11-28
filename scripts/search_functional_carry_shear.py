#!/usr/bin/env python3
"""Replace3half states by parity+carry, then activate the carry by a unit shear.

The old equal-half2output chart is EXACTLY ruled out by XOR3. This different
chart has a true auxiliary BEFORE the proven decoder change; afterwards it
has nonzero weights on both operands. Counts are physical, no aux hidden.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_functional_two_state_parity import finite_case,geometry,solve_rows,repair_cell,embed_shared
from scripts.descent_functional_two_state_parity import descend
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.dyadic_terminal_fold_qubo import folded_bits
from sat_qubo.dyadic_unit_shear import activate_low_prefix_carriers


def search(output,seconds,method='LP',control=False):
    import gurobipy as gp
    case=finite_case('first_bit');old=np.asarray([folded_bits(tuple(row)) for row in case['parents'][:,:8]])
    case['carrier_hint']=(np.sum(old[:,[17,18,19]],axis=1)>=2).astype(np.int64)
    if control:
        count=np.sum(case['parents'][:,[5,6,7]],axis=1)
        case.update(geometry(case['parents'],count%2,'first_bit'));case['carrier_hint']=count//2
    envelope=dict(format='cryptoqubo.functional-carry-shear.v1',control=control,method=method,
        public_catalog_mutated=False,physical_variables=22,auxiliary_bits_before_shear=1,
        coefficient_bounds_imposed=False,uniform_linear_leaf_family_proved=False)
    def checkpoint(result):envelope['result']=result;atomic_json(output,envelope)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        if method=='LP':result=descend(case,env,seconds,0,checkpoint)
        else:result=solve_rows(case,env,seconds,0,case['carrier_hint'])
    checkpoint(result)
    if result['status']=='integer_functional_sat':
        functional=result.get('result',result);q,audit=repair_cell(case,functional['coefficients'])
        envelope['cell_audit']=audit
        if not control:
            source=embed_shared(case,q,audit);leaf=activate_low_prefix_carriers(source,(21,))
            if leaf['auxiliary_bits']!=0:raise AssertionError('unreported carrier auxiliary')
            envelope['best_certificate']=leaf
        envelope['status']='verified_control' if control else 'verified_sat'
    else:envelope['status']='unknown'
    checkpoint(result)
    print({'status':envelope['status'],'method':method,'LPs':result.get('LPs'),
        'fiber_deficit':result.get('minimum_fiber_deficit'),'covered_rows':result.get('maximum_covered_parent_rows'),
        'metrics':envelope.get('best_certificate',{}).get('metrics')},flush=True)
    return envelope


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=35);p.add_argument('--method',choices=['LP','MIP'],default='LP')
    p.add_argument('--control',action='store_true');a=p.parse_args();search(a.output,a.seconds,a.method,a.control)

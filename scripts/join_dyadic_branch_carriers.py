#!/usr/bin/env python3
"""Test literal-oriented counters and low-unit-class gauges as global carries.

Eight majority orientations and up to256 three-bit branch-complement gauges
form a small structured family. Each fixed representative field receives an
unbounded LP feasibility check on ALL correct parent rows, then an integer
whole-cube audit. No conditional multiplication of branch QUBOs is assumed.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_functional_two_state_parity import (
    finite_case, selected_rows, normalize_fixed_chart, repair_cell, embed_shared,
)
from sat_qubo.dyadic_terminal_fold_qubo import folded_bits
from sat_qubo.dyadic_unit_shear import activate_low_prefix_carriers


def carrier_fields():
    old=np.asarray([folded_bits(tuple((word>>j)&1 for j in range(8))) for word in range(256)])
    half=old[:,[17,18,19]];classes=np.arange(256)&7;seen=set()
    # First test globally oriented full adders; then complement their carries
    # on low-bit branches. Global carry complementation is an exact gauge,
    # hence canonicalize the first raw word to0.
    for gauge in range(256):
        for orientation in range(8):
            literals=half ^ ((orientation>>np.arange(3))&1)
            carrier=(literals.sum(axis=1)>=2).astype(np.int64)
            carrier^=((gauge>>classes)&1)
            carrier^=carrier[0]
            key=carrier.tobytes()
            if key in seen:continue
            seen.add(key)
            yield dict(orientation=orientation,branch_complement_mask=gauge),carrier


def run(output,seconds=45,lp_slice=1):
    import gurobipy as gp
    case=finite_case('first_bit');started=time.monotonic();deadline=started+seconds
    report=dict(format='cryptoqubo.dyadic-branch-carrier-join.v1',status='unknown',
        public_catalog_mutated=False,uniform_linear_leaf_family_proved=False,
        attempted_fields=0,status_histogram={},trace=[],full_leaf_constructed=False)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('fixed_structured_global_carrier',env=env) as model:
            model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=1
            model.Params.FeasibilityTol=1e-9
            q=model.addMVar(case['matrix'].shape[1],lb=-gp.GRB.INFINITY)
            model.addMConstr(case['matrix'].astype(float),q,gp.GRB.GREATER_EQUAL,case['threshold'].astype(float))
            chosen=None
            for structure,carrier in carrier_fields():
                if time.monotonic()>=deadline:break
                if chosen is not None:model.remove(chosen)
                zeros,_=selected_rows(case,carrier)
                chosen=model.addMConstr(zeros.astype(float),q,gp.GRB.EQUAL,np.zeros(len(zeros)))
                model.Params.TimeLimit=max(.01,min(lp_slice,deadline-time.monotonic()))
                model.optimize();status=int(model.Status);report['attempted_fields']+=1
                histogram=report['status_histogram'];histogram[str(status)]=histogram.get(str(status),0)+1
                if status==gp.GRB.OPTIMAL:
                    result=normalize_fixed_chart(case,carrier,env,q.X)
                    report['trace'].append(dict(structure=structure,result=result))
                    if result['status']=='integer_functional_sat':
                        repaired,audit=repair_cell(case,result['coefficients'])
                        certificate=embed_shared(case,repaired,audit)
                        activated=activate_low_prefix_carriers(certificate,(certificate['variables']-1,))
                        # activate_low_prefix_carriers returns the complete
                        # reverified leaf, not an assumed algebraic transfer.
                        report.update(status='verified_sat',full_leaf_constructed=True,
                            best_certificate=activated,winning_structure=structure)
                        break
                elif status==gp.GRB.MEM_LIMIT:
                    report['resource_stop']='SoftMemLimit, not infeasibility';break
    report.update(seconds=time.monotonic()-started,
        numerical_exclusions_not_exact_UNSAT=True,exhaustive_family=False)
    atomic_json(output,report)
    print({k:report[k] for k in ('status','attempted_fields','seconds','full_leaf_constructed')},flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=45);p.add_argument('--lp-slice',type=float,default=1)
    a=p.parse_args();run(a.output,a.seconds,a.lp_slice)

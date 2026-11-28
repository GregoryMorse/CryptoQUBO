#!/usr/bin/env python3
"""Unbounded functional-row feasibility for top-weight parity rechartings.

For kappa=2048, kappa*(H XOR T) is congruent to kappa*H plus
kappa*sum(T) modulo4096. This is a decoder identity, not a separator
theorem. Numeric LP failures are scoped UNKNOWN, not exact UNSAT.
"""
from __future__ import annotations
import argparse
import itertools
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_dyadic_half_weight_state_fold import chart,repair_case
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates


def twists(size):
    seen=set()
    preferred=(0,1,2,5,6,7,8,12,13,15)
    for value in [(),tuple(i for i in preferred if i<size)]:
        if value not in seen:seen.add(value);yield value
    for count in (1,2):
        for value in itertools.combinations(range(size),count):
            if value not in seen:seen.add(value);yield value
    for mask in range(256):
        value=tuple(i for i in range(8) if mask>>i&1)
        if value not in seen:seen.add(value);yield value
    for value in itertools.combinations(range(size),3):
        if value not in seen:seen.add(value);yield value


def probe(group,output,seconds):
    import gurobipy as gp
    begin=time.monotonic();records=[];seen=set();report=dict(
        format='cryptoqubo.dyadic-top-weight-parity-gauge.v1',modulus=4096,
        group=group,records=records,status='running',public_catalog_mutated=False,
        uniform_linear_recurrence_proved=False,exhaustive_radix_search=False)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for twist in twists(8+12-len(group)):
            if time.monotonic()-begin>=seconds:break
            record=dict(twist=twist,status='unknown');started=time.monotonic()
            try:case=chart(group,twist=twist)
            except ValueError as error:
                record.update(status='rejected_zero_decoder',reason=str(error));records.append(record);continue
            signature=case['words'].tobytes()
            if signature in seen:continue
            seen.add(signature)
            with gp.Model('functional_parity_gauge',env=env) as model:
                model.Params.Threads=1;model.Params.Method=1
                model.Params.TimeLimit=max(.05,min(2,seconds-(time.monotonic()-begin)))
                model.Params.FeasibilityTol=1e-9;model.Params.SoftMemLimit=2
                coef=model.addMVar(case['zero'].shape[1],lb=-gp.GRB.INFINITY)
                model.addMConstr(case['zero'].astype(float),coef,gp.GRB.EQUAL,np.zeros(256))
                model.addMConstr(case['flipped'].astype(float),coef,gp.GRB.GREATER_EQUAL,np.ones(256))
                model.setObjective(0);model.optimize();record['numeric_status']=int(model.Status)
                if model.SolCount:
                    record['numeric_feasible']=True
                    for candidate in common_denominator_candidates(coef.X,case['zero'],maximum=10000,denominator_limit=128):
                        if np.all(case['flipped']@np.asarray(candidate)>=1):
                            record.update(repair_case(case,candidate));break
            record['seconds']=time.monotonic()-started;records.append(record)
            report.update(seconds=time.monotonic()-begin,attempted=len(seen))
            atomic_json(output,report)
            if record['status']=='sat':report['status']='verified_sat';break
        else:report['candidate_list_finished']=True
    if report['status']=='running':report['status']='finished_without_certificate'
    report['seconds']=time.monotonic()-begin;atomic_json(output,report)
    print({'group':group,'status':report['status'],'attempted':len(seen)},flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--group',choices=['all','9','10'],required=True)
    parser.add_argument('--output',type=Path,required=True);parser.add_argument('--seconds',type=float,default=55)
    args=parser.parse_args();probe({'all':(9,10,11),'9':(9,11),'10':(10,11)}[args.group],args.output,args.seconds)

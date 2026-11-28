"""A small unbounded ANY-QUBO master for a Boolean residual and two states.

Every input needs at least one zero-energy output of the correct parity, not
all correct representatives. Affine input parity is absorbed into the radix
high-bit offset/weights. Feasibility precedes coefficient optimization. Only
an exhaustive integer cell audit makes a numerical point a certificate.
"""
from __future__ import annotations

import argparse
import itertools
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.polish_streaming_fixed_leaf import features, common_denominator_candidates, atomic_json


H5=56190271


def cell_geometry(truth, inputs):
    if not 1 <= inputs <= 5 or not 0 <= truth < (1 << (1 << inputs)):
        raise ValueError('one-to-five input Boolean truth table required')
    words=np.asarray([pattern+(output << inputs)
                      for pattern in range(1 << inputs) for output in range(4)], dtype=np.uint64)
    _, matrix=features(words, inputs+2)
    raw=((np.arange(1 << inputs)[:, None] >> np.arange(inputs)) & 1).astype(np.int8)
    affine=np.column_stack((np.ones(len(raw), dtype=np.int8), raw))
    carry=np.asarray([(truth >> x) & 1 for x in range(len(raw))], dtype=np.int8)
    parity=np.tile((0,1,1,0), len(raw)).astype(np.int8)
    patterns=np.repeat(np.arange(len(raw)), 4)
    return dict(inputs=inputs, truth=truth, matrix=matrix, affine=affine,
                carry=carry, parity=parity, patterns=patterns)


def audit_cell(g, phase, coefficients):
    if len(phase) != g['inputs']+1 or any(v not in (0,1) for v in phase):
        raise ValueError('Boolean affine phase required')
    if len(coefficients) != g['matrix'].shape[1] or any(type(v) is not int for v in coefficients):
        raise ValueError('integer polynomial of the right dimension required')
    if sum(map(abs,coefficients)) >= 2**50:
        raise ValueError('unsafe integer audit')
    residual=(g['carry']+g['affine'].astype(np.int64) @ np.asarray(phase)) % 2
    wrong=g['parity'] != residual[g['patterns']]
    energy=g['matrix'].astype(np.int64) @ np.asarray(coefficients, dtype=np.int64)
    if np.any(energy < wrong):
        raise ValueError('cell has negative energy or a wrong-parity zero')
    grid=energy.reshape(-1,4)
    if not np.all(np.any(grid == 0, axis=1)):
        raise ValueError('cell misses an input fiber')
    witnesses=[list(map(int,np.flatnonzero(row==0))) for row in grid]
    return dict(input_patterns=len(grid), full_cube_assignments=len(energy),
        integer_arithmetic=True, zero_output_words=witnesses,
        wrong_parity_gap=int(energy[wrong].min()),
        maxQ=max(map(abs, coefficients)), nnz=sum(v!=0 for v in coefficients),
        L1=sum(map(abs,coefficients)))


def face_candidates(g):
    raw=g['affine'][:,1:]; seen=set()
    candidates=[('constant0',np.zeros(len(raw),dtype=np.int8))]
    candidates.extend((f'input{i}',raw[:,i]) for i in range(g['inputs']))
    for indices in itertools.combinations(range(g['inputs']),2):
        for signs in itertools.product((0,1),repeat=2):
            candidates.append((f'and{indices}/{signs}', np.prod(raw[:,indices]^np.asarray(signs),axis=1)))
    for indices in itertools.combinations(range(g['inputs']),3):
        for signs in itertools.product((0,1),repeat=3):
            candidates.append((f'maj{indices}/{signs}', ((raw[:,indices]^np.asarray(signs)).sum(axis=1)>=2).astype(np.int8)))
    for name, second in candidates:
        # Simultaneous complement of both outputs is an exact parity gauge.
        if second[0]:
            second=1-second
        key=np.packbits(second,bitorder='little').tobytes()
        if key in seen:
            continue
        seen.add(key)
        first=g['carry']^second
        yield name, 4*np.arange(len(raw))+first+2*second


def run(truth, output, inputs=5, seconds=65, joint_only=False):
    import gurobipy as gp
    if not 1 <= seconds <= 120:
        raise ValueError('finite small-cell budget required')
    started=time.monotonic(); deadline=started+seconds; g=cell_geometry(truth,inputs)
    matrix=g['matrix']; float_matrix=matrix.astype(float); best=None; stages=[]

    def recover(values, phase, selected):
        nonlocal best
        for q in common_denominator_candidates(values, matrix[selected], maximum=100000, denominator_limit=512):
            try:
                audit=audit_cell(g,phase,q)
            except ValueError:
                continue
            best=dict(inputs=inputs, state_bits=2, truth_table=truth,
                      affine_phase=tuple(phase), coefficients=q,
                      coefficient_order='linears(inputs then states), pairs(i<j), constant',
                      verification=audit, deterministic_output_required=False,
                      output_states_are_equal_high_radix_digits=True)
            return True
        return False

    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0); env.setParam('ThreadLimit',1); env.start()
        counts={}
        for name, selected in (() if joint_only else face_candidates(g)):
            if time.monotonic()-started > min(10, seconds/4) or best is not None:
                break
            with gp.Model('small_parity_fixed_face_LP',env=env) as model:
                model.Params.Threads=1; model.Params.Method=1; model.Params.SoftMemLimit=1
                model.Params.TimeLimit=min(.5, deadline-time.monotonic())
                model.Params.FeasibilityTol=1e-9
                q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
                rhs=(g['parity']!=g['carry'][g['patterns']]).astype(float)
                model.addMConstr(float_matrix,q,gp.GRB.GREATER_EQUAL,rhs)
                model.addMConstr(float_matrix[selected],q,gp.GRB.EQUAL,np.zeros(len(selected)))
                model.setObjective(0); model.optimize()
                status=int(model.Status); counts[str(status)]=counts.get(str(status),0)+1
                if model.SolCount:
                    stages.append(dict(name='fixed_face', second_state=name,
                        integer_certificate_recovered=recover(q.X,(0,)*(inputs+1),selected)))
        stages.insert(0,dict(name='unbounded_fixed_face_LPs', numeric_status_counts=counts,
            scope='finite prescribed representatives; not ANY-infeasibility evidence'))
        if best is None and deadline-time.monotonic() > .2:
            with gp.Model('small_affine_ANY_parity_cell',env=env) as model:
                model.Params.Threads=1; model.Params.SoftMemLimit=1; model.Params.MIPFocus=1
                model.Params.TimeLimit=deadline-time.monotonic()
                model.Params.FeasibilityTol=1e-9; model.Params.IntFeasTol=1e-9
                model.Params.PreSOS1BigM=0
                q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
                delta=model.addMVar(inputs+1,vtype=gp.GRB.BINARY)
                residual=model.addMVar(1 << inputs,vtype=gp.GRB.BINARY)
                wrap=model.addMVar(1 << inputs,lb=0,ub=(inputs+2)//2,vtype=gp.GRB.INTEGER)
                model.addConstr(g['affine'].astype(float) @ delta+g['carry']==residual+2*wrap)
                sign=1-2*g['parity'].astype(float)
                model.addConstr(float_matrix @ q >= sign*residual[g['patterns']]+g['parity'])
                choose=model.addMVar(len(matrix),vtype=gp.GRB.BINARY)
                model.addConstr(choose <= (1-g['parity'])-sign*residual[g['patterns']])
                scalar_q=q.tolist()
                for row in range(len(matrix)):
                    model.addGenConstrIndicator(choose[row].item(),True,
                        gp.LinExpr(float_matrix[row].tolist(),scalar_q),gp.GRB.EQUAL,0)
                for pattern in range(1 << inputs):
                    model.addConstr(choose[4*pattern:4*pattern+4].sum()==1)
                # Identical high decoder weights permit swapping the two states.
                model.addConstr(q[inputs] <= q[inputs+1])
                model.setObjective(0); model.optimize()
                stage=dict(name='joint_affine_ANY_native_indicators', numeric_status=int(model.Status),
                    solutions=int(model.SolCount), nodes=float(model.NodeCount), seconds=float(model.Runtime),
                    integer_certificate_recovered=False, exact_UNSAT_certificate_exported=False)
                if model.SolCount:
                    stage['integer_certificate_recovered']=recover(q.X,tuple(map(int,np.rint(delta.X))),
                        np.flatnonzero(choose.X>.5))
                stages.append(stage)
    report=dict(format='cryptoqubo.affine-parity-relation-cell.v1',
        status='verified_parity_cell' if best else 'no_verified_incumbent',
        truth_table=truth,inputs=inputs,state_bits=2,full_cube_assignments=len(matrix),
        stages=stages,seconds=time.monotonic()-started,joint_only=joint_only,
        coefficient_search='continuous unbounded feasibility then exact integer audit',
        global_infeasibility_proved=False,uniform_linear_recurrence_proved=False,
        public_catalog_mutated=False)
    if best is not None:
        report['best_certificate']=best
    atomic_json(output,report)
    print({k:report[k] for k in ('status','truth_table','inputs','seconds')},flush=True)
    return report


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--truth',type=lambda s:int(s,0),default=H5)
    p.add_argument('--inputs',type=int,default=5)
    p.add_argument('--seconds',type=float,default=65)
    p.add_argument('--joint-only',action='store_true')
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.truth,a.output,a.inputs,a.seconds,a.joint_only)

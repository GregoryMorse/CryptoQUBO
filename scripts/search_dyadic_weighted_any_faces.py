"""Cheap LP-guided representative selection, with no coefficient envelope.

Do not pin an arbitrary zero face before looking at the coefficient cone.
For each fixed affine phase, minimize a positive weighted sum of valid-row
energies. Alternate the per-unit representative choices using the resulting
energies, reweight uncovered groups, and restart small choices on stagnation.
Objective zero certifies that every selected unit representative is zero.
Positive objectives/local minima are NOT infeasibility certificates. Only
exact integer reconstruction/full-cube audit can return a positive leaf.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_dyadic_repeated_input_lift import make_case,required,accept,ordered_phases
from scripts.probe_dyadic_projected_top_pair_lift import projected_control
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def valid_groups(case,rhs):
    groups=[rows[rhs[rows]==0] for rows in case['groups'].values()]
    return groups if all(len(rows) for rows in groups) else None


def choose_minimum_rows(energy,groups,rng,explore=False):
    selected=[]
    for rows in groups:
        minimum=float(np.min(energy[rows]))
        if explore and minimum>1e-7:
            selected.append(int(rng.choice(rows)))
        else:
            tied=rows[energy[rows]<=minimum+1e-8]
            selected.append(int(rng.choice(tied)))
    return np.asarray(selected,dtype=np.int64)


def run(parent,output,d=0,seconds=35,control=False,seed=0,loops=32):
    import gurobipy as gp
    if not 1<=seconds<=90 or not 1<=loops<=128:raise ValueError('finite LP portfolio bound required')
    started=time.monotonic();deadline=started+seconds
    case=make_case(parent,d,control);g=case['g'];matrix=g['matrix'].astype(float)
    invalid=case['case']['reduced']['invalid_matrix'];rng=np.random.default_rng(seed)
    known=projected_control(case['case'],parent,output.with_name(output.stem+'_control_seed.json')) if control else None
    phases=[known[1]] if known else list(ordered_phases(g['old'],case['case']['active_old'].index(5)))
    best=None;best_score=None;best_numeric=None;stages=[];solved=0;coverage_rejections=0
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('weighted_ANY_zero_representative_LP',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.Method=1
            model.Params.FeasibilityTol=1e-9
            q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
            constraints=model.addMConstr(matrix,q,gp.GRB.GREATER_EQUAL,np.zeros(len(matrix)))
            model.addMConstr(invalid.astype(float),q,gp.GRB.GREATER_EQUAL,np.ones(len(invalid)))
            for phase in phases:
                if best is not None or deadline-time.monotonic()<.1:break
                rhs=required(case,phase);groups=valid_groups(case,rhs)
                if groups is None:coverage_rejections+=1;continue
                constraints.RHS=rhs.astype(float);importance=np.ones(len(groups));last=None;stagnant=0
                selected=(np.asarray(known[2]) if known else np.asarray([rows[0] for rows in groups]))
                local_best=0;local_solved=0
                for iteration in range(loops):
                    if deadline-time.monotonic()<.05:break
                    # A nonnegative combination of constrained valid energies
                    # has a rigorous lower bound0, without bounding q.
                    objective=importance @ matrix[selected]
                    model.setObjective(objective @ q)
                    model.Params.TimeLimit=min(.5,deadline-time.monotonic());model.optimize();solved+=1;local_solved+=1
                    if not model.SolCount:break
                    energy=matrix @ q.X
                    selected=choose_minimum_rows(energy,groups,rng,explore=False)
                    minima=energy[selected];covered=minima<=1e-7
                    count=int(covered.sum());local_best=max(local_best,count)
                    score=(-count,float(np.maximum(minima,0).sum()))
                    if best_score is None or score<best_score:
                        best_score=score;best_numeric=dict(phase=phase,covered_groups=count,
                            total_groups=len(groups),sum_minimum_valid_energies=score[1],
                            numeric_coefficients=list(map(float,q.X)),minimum_rows=list(map(int,selected)),
                            numeric_only_not_a_catalog_certificate=True)
                    if count==len(groups):
                        best=accept(case,phase,q.X,selected)
                        if best is not None:break
                    signature=tuple(map(int,selected))
                    stagnant=stagnant+1 if signature==last else 0;last=signature
                    importance=np.where(covered,np.maximum(importance*.8,1),np.minimum(importance*2,32))
                    if stagnant>=2 or iteration%5==4:
                        selected=choose_minimum_rows(energy,groups,rng,explore=True)
                        stagnant=0
                    if iteration%11==10:
                        importance[:]=1
                        selected=np.asarray([int(rng.choice(rows)) for rows in groups])
                stages.append(dict(phase=phase,LPs=local_solved,best_numeric_covered_groups=local_best,
                    total_groups=len(groups),complete_phase_or_face_search=False))
    report=dict(format='cryptoqubo.weighted-ANY-face-LPs.v1',
        status='verified_finite_lift' if best else 'no_verified_incumbent',
        modulus=1024,physical_variables=case['case']['physical_variables'],auxiliary_bits=0,
        coefficient_envelope=None,LPs_solved=solved,phases_with_missing_arithmetic_coverage=coverage_rejections,
        phases_tested=len(stages),stages=stages,best_numeric_candidate=best_numeric,
        method='alternate unbounded LP coefficient optimization and per-unit representative selection',
        complete_inherited_zero_chart_not_pinned=True,local_optimum_or_timeout_is_not_UNSAT=True,
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False,control=control,
        seconds=time.monotonic()-started)
    if best:report['best_certificate']=best
    atomic_json(output,report)
    print(dict(status=report['status'],LPs=solved,
        best_numeric_covered_groups=best_numeric['covered_groups'] if best_numeric else None,
        seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--portfolio',type=Path);parser.add_argument('--index',type=int)
    parser.add_argument('--d',type=int,choices=(0,1),default=0);parser.add_argument('--seed',type=int,default=0)
    parser.add_argument('--seconds',type=float,default=35);parser.add_argument('--loops',type=int,default=32)
    parser.add_argument('--control',action='store_true');parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    parent=(json.loads(args.portfolio.read_text())['representatives'][args.index]['certificate']
            if args.portfolio else compile_shared_inverse_leaf(512))
    run(parent,args.output,args.d,args.seconds,args.control,args.seed,args.loops)

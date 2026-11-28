"""Warm-start a fixed-phase maximum-coverage master from a genuine LP face.

Unlike an all-units feasibility master, the partial seed is a FEASIBLE
incumbent. Maximize covered unit groups with native zero indicators, without
fixing old representatives or bounding coefficients. Partial faces remain
research artifacts, never catalog entries. Complete coverage still requires
exact integer reconstruction, domain repair and a full child-cube audit.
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
from scripts.probe_dyadic_repeated_input_lift import make_case,required,accept
from scripts.search_dyadic_weighted_any_faces import valid_groups
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def validate_seed(case,source):
    point=source['best_numeric_candidate'];g=case['g'];phase=tuple(point['phase'])
    q=np.asarray(point['numeric_coefficients'],dtype=float)
    if len(q)!=g['matrix'].shape[1] or not np.all(np.isfinite(q)):raise ValueError('finite aligned coefficient seed required')
    rhs=required(case,phase);groups=valid_groups(case,rhs)
    if groups is None:raise ValueError('source phase lacks unit coverage')
    energy=g['matrix'].astype(float) @ q
    invalid=case['case']['reduced']['invalid_matrix'].astype(float) @ q
    if np.any(energy<rhs-1e-7) or np.any(invalid<1-1e-7):raise ValueError('seed does not lie in the coefficient cone')
    selected=np.asarray([rows[np.argmin(energy[rows])] for rows in groups])
    covered=energy[selected]<=1e-7
    if int(covered.sum())!=point['covered_groups']:raise ValueError('source coverage claim incorrect')
    return q,phase,rhs,groups,selected,covered


def feasible_coverage_start(case,q,phase):
    """Produce an honestly feasible numeric start, never an exact certificate."""
    g=case['g'];q=np.asarray(q,dtype=float).copy();rhs=required(case,phase)
    matrix=g['matrix'].astype(float);invalid=case['case']['reduced']['invalid_matrix'].astype(float)
    if q.shape!=(matrix.shape[1],) or not np.all(np.isfinite(q)):
        raise ValueError('finite aligned coefficient start required')
    # Constant is LAST in this repository's polynomial order.
    if not (np.all(matrix[:,-1]==1) and np.all(invalid[:,-1]==1)):
        raise AssertionError('constant coordinate ordering changed')
    deficit=max(float(np.max(rhs-matrix @ q)),float(np.max(1-invalid @ q)),0.)
    bump=float(np.ceil(deficit)) if deficit>1e-7 else 0.
    q[-1]+=bump;energy=matrix @ q
    if np.any(energy<rhs-1e-7) or np.any(invalid @ q<1-1e-7):
        raise ValueError('warmstart failed the coefficient-cone audit')
    groups=[rows[rhs[rows]==0] for rows in case['groups'].values()]
    if any(not len(rows) for rows in groups):raise ValueError('fixed phase misses an actual unit')
    selected=np.asarray([rows[np.argmin(energy[rows])] for rows in groups],dtype=np.int64)
    return q,rhs,groups,selected,energy[selected]<=1e-7,bump


def fixed_phase_zero_support(matrix,rhs,semantic,proof):
    """Specialize a CHECKED identity to a phase; irrelevant cuts are omitted.

    Recheck the integer moment identity and strict contradiction before a
    selector inequality is used. The caller replays every source identity;
    identities irrelevant to this particular phase add no selector constraint.
    """
    from scripts.search_dyadic_sat_lp_any import verify_farkas_conflict
    zeros=proof['zero_rows']
    if any(rhs[i] for i in zeros):return None
    if sum(int(rhs[i])*weight for i,weight in zip(proof['gap_rows'],proof['gap_weights']))<=0:return None
    verify_farkas_conflict(matrix,rhs,semantic,proof)
    return tuple(sorted(zeros))


def coverage_cut_seeds(parent,source,case,phase,*,seed_record=None,cube_record=None,maximum_cuts=10000):
    """Replay source proofs before applying their moment identities to a new grouping."""
    from scripts.search_dyadic_joint_phase_sat_lp import phase_selection_cnf,seed_transfers
    from scripts.generate_dyadic_parity_cube_cuts import cube_context,verify_cube_record,checked_cube_proof
    if not 1<=maximum_cuts<=50000:raise ValueError('bounded finite cut budget required')
    semantic=case['g']['matrix'];invalid=case['case']['reduced']['invalid_matrix']
    matrix=np.vstack((semantic,invalid)).astype(np.int64)
    rhs=np.concatenate((required(case,phase),np.ones(len(invalid),dtype=np.int8)))
    supports=set();audits={}
    if seed_record:
        proofs=seed_transfers(parent,source,case,phase_selection_cnf(case),seed_record,case['d'],case['control'])
        audits['all_source_Farkas_cuts_replayed']=len(proofs)
        for proof in proofs:
            support=fixed_phase_zero_support(matrix,rhs,semantic,proof)
            if support and len(supports)<maximum_cuts:supports.add(support)
    if cube_record:
        audits['source_cube_replay']=verify_cube_record(parent,case,cube_record)
        context=cube_context(case)
        for flat in cube_record['cuts']:
            if len(supports)>=maximum_cuts:break
            # Avoid reconstructing identities that cannot constrain this phase.
            if any(rhs[i] for i in flat[:4]) or not any(rhs[i] for i in flat[4:8]):continue
            proof=checked_cube_proof(context,flat)
            support=fixed_phase_zero_support(matrix,rhs,semantic,proof)
            if support:supports.add(support)
    return sorted(supports),dict(audits,distinct_fixed_phase_zero_supports=len(supports),maximum_cuts=maximum_cuts)


def run(parent,source,output,d=0,seconds=55,control=False,*,all_physical=False,digit_multiplier=1,
        seed_record=None,cube_record=None):
    import gurobipy as gp
    if not 1<=seconds<=120:raise ValueError('bounded finite refinement required')
    if not all_physical and digit_multiplier!=1:raise ValueError('odd regrouping requires all physical energies')
    started=time.monotonic()
    if all_physical:
        from scripts.search_dyadic_controller_coupled_sat_lp import make_all_physical_case,all_physical_seed,all_physical_accept
        case=make_all_physical_case(parent,d,control,digit_multiplier=digit_multiplier)
        sq,phase,_,_,_,_=all_physical_seed(case,source);acceptor=all_physical_accept
    else:
        case=make_case(parent,d,control);sq,phase,_,_,_,_=validate_seed(case,source);acceptor=accept
    g=case['g'];sq,rhs,groups,selected,covered,start_bump=feasible_coverage_start(case,sq,phase)
    cuts,cut_audit=coverage_cut_seeds(parent,source,case,phase,seed_record=seed_record,cube_record=cube_record)
    matrix=g['matrix'].astype(float);correct=np.flatnonzero(rhs==0);location={int(r):i for i,r in enumerate(correct)}
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('fixed_phase_maximum_ANY_zero_coverage',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.MIPFocus=1
            model.Params.PreSOS1BigM=0;model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            model.Params.TimeLimit=max(.1,seconds-(time.monotonic()-started))
            q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
            model.addMConstr(matrix,q,gp.GRB.GREATER_EQUAL,rhs.astype(float))
            invalid=case['case']['reduced']['invalid_matrix']
            model.addMConstr(invalid.astype(float),q,gp.GRB.GREATER_EQUAL,np.ones(len(invalid)))
            choose=model.addMVar(len(correct),vtype=gp.GRB.BINARY);scalars=q.tolist()
            for i,row in enumerate(correct):
                model.addGenConstrIndicator(choose[i].item(),True,
                    gp.LinExpr(matrix[row].tolist(),scalars),gp.GRB.EQUAL,0)
            for rows in groups:model.addConstr(choose[[location[int(r)] for r in rows]].sum()<=1)
            for support in cuts:model.addConstr(choose[[location[int(r)] for r in support]].sum()<=len(support)-1)
            q.Start=sq;cs=np.zeros(len(correct))
            for row in selected[covered]:cs[location[int(row)]]=1
            choose.Start=cs
            model.setObjective(choose.sum(),gp.GRB.MAXIMIZE);model.optimize()
            best=None;coverage=None;point=None
            if model.SolCount:
                energy=matrix @ q.X
                rows=np.asarray([r[np.argmin(energy[r])] for r in groups])
                coverage=int((energy[rows]<=1e-7).sum())
                point=dict(phase=phase,numeric_coefficients=list(map(float,q.X)),
                    covered_groups=coverage,total_groups=len(groups),minimum_rows=list(map(int,rows)),
                    numeric_only_not_a_catalog_certificate=True)
                if coverage==len(groups):best=acceptor(case,phase,q.X,rows)
            report=dict(format='cryptoqubo.partial-zero-face-refinement.v1',
                status='verified_finite_lift' if best else 'no_verified_complete_leaf',
                physical_variables=case['case']['physical_variables'],modulus=1024,auxiliary_bits=0,
                fixed_phase=phase,initial_numeric_covered_groups=int(covered.sum()),
                final_numeric_covered_groups=coverage,total_groups=len(groups),
                numeric_status=int(model.Status),solutions=int(model.SolCount),nodes=float(model.NodeCount),
                numeric_coverage_objective=float(model.ObjVal) if model.SolCount else None,
                numeric_coverage_bound=float(model.ObjBound),best_numeric_candidate=point,
                search_architecture=case.get('search_architecture','projected_controller_independent_energy'),
                repeated_digit_multiplier=case.get('repeated_digit_multiplier',1),
                exact_seed_cut_audit=cut_audit,numeric_start_constant_bump=start_bump,
                coefficient_envelope=None,all_old_representatives_released=True,
                global_infeasibility_proved=False,exact_UNSAT_certificate_exported=False,
                partial_faces_are_not_catalog_entries=True,public_catalog_mutated=False,
                seconds=time.monotonic()-started,control=control)
            if best:report['best_certificate']=best
    atomic_json(output,report)
    print({k:report[k] for k in ('status','initial_numeric_covered_groups','final_numeric_covered_groups','seconds')},flush=True)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--portfolio',type=Path);parser.add_argument('--index',type=int)
    parser.add_argument('--source',type=Path,required=True);parser.add_argument('--d',type=int,choices=(0,1),default=1)
    parser.add_argument('--seconds',type=float,default=55);parser.add_argument('--control',action='store_true')
    parser.add_argument('--all-physical-energies',action='store_true')
    parser.add_argument('--digit-multiplier',type=int,choices=range(1,16,2),default=1)
    parser.add_argument('--seed-conflicts',type=Path);parser.add_argument('--cube-cut-seeds',type=Path)
    parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    parent=(json.loads(args.portfolio.read_text())['representatives'][args.index]['certificate']
            if args.portfolio else compile_shared_inverse_leaf(512))
    run(parent,json.loads(args.source.read_text()),args.output,args.d,args.seconds,args.control,
        all_physical=args.all_physical_energies,digit_multiplier=args.digit_multiplier,
        seed_record=json.loads(args.seed_conflicts.read_text()) if args.seed_conflicts else None,
        cube_record=json.loads(args.cube_cut_seeds.read_text()) if args.cube_cut_seeds else None)

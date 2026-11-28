"""Positive-only native ANY search on the rebuilt smaller-digit domain.

All physical energy coordinates and (optionally) all affine high phases are
available. Indicator constraints leave coefficient magnitudes unbounded.
Quadratic cube identities supply necessary selector cuts, not Sidon tests.
Search binaries are never counted as physical variables. Partial coverage,
numeric bounds, and timeouts do not certify a complete leaf or global UNSAT.
"""
from __future__ import annotations
import argparse
import hashlib
from itertools import combinations
import json
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.probe_dyadic_smaller_digit_lift import make_small_digit_case,small_digit_accept
from scripts.probe_dyadic_repeated_input_lift import required
from scripts.refine_dyadic_partial_zero_faces import feasible_coverage_start
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def quadratic_cube_cuts(case,*,maximum=1024,maximum_faces=131072):
    """Checked alternating eight-corner identities inside this exact care set.

    If four chosen zero corners have opposing nonnegative corners, at least
    one of which has a required positive gap, the four choices cannot coexist.
    A static-invalid witness gives an unconditional cut. A semantic witness
    gives a cut conditional on its actual high-carry bit being wrong.
    """
    g=case['g'];n=g['core'];semantic=g['matrix'];invalid=case['case']['reduced']['invalid_matrix']
    if not 3<=n<=15 or not 0<=maximum<=4096 or not 1<=maximum_faces<=262144:
        raise ValueError('bounded cube inventory required')
    matrix=np.vstack((semantic,invalid)).astype(np.int64)
    words=(matrix[:,:n] @ (np.uint64(1)<<np.arange(n,dtype=np.uint64))).astype(np.uint64)
    if len(set(map(int,words)))!=len(words) or not np.array_equal(features(words,n)[1],matrix):
        raise ValueError('unique true Boolean feature rows required')
    labels=np.full(len(semantic),-1,dtype=np.int64)
    for label,rows in enumerate(case['groups'].values()):
        if np.any(labels[rows]!=-1):raise ValueError('unit groups overlap')
        labels[rows]=label
    if np.any(labels<0):raise ValueError('semantic unit partition is incomplete')
    lookup=np.full(1<<n,-1,dtype=np.int64);lookup[words]=np.arange(len(words))
    universe=np.arange(1<<n,dtype=np.uint64);cuts=[];seen=set();faces=0
    even=np.asarray([0,3,5,6]);odd=np.asarray([1,2,4,7])
    if not maximum:return [],dict(exact_cube_cuts=0,faces_scanned=0)
    for axes in combinations(range(n),3):
        if not any(axis>=g.get('old',0) for axis in axes):continue
        mask=sum(1<<axis for axis in axes);bases=universe[(universe & np.uint64(mask))==0]
        remaining=maximum_faces-faces
        if remaining<=0:break
        bases=bases[:remaining];faces+=len(bases)
        shifts=np.asarray([sum(((pattern>>j)&1)<<axis for j,axis in enumerate(axes)) for pattern in range(8)],dtype=np.uint64)
        rows=lookup[bases[:,None]|shifts];rows=rows[np.all(rows>=0,axis=1)]
        for facet in rows:
            if not np.array_equal(matrix[facet[even]].sum(axis=0),matrix[facet[odd]].sum(axis=0)):
                raise AssertionError('quadratic cube moment identity failed')
            for side,other in ((even,odd),(odd,even)):
                zero=tuple(sorted(map(int,facet[side])))
                if any(row>=len(semantic) for row in zero) or len(set(map(int,labels[list(zero)])))<4:continue
                gaps=tuple(map(int,facet[other]));static=[row for row in gaps if row>=len(semantic)]
                witnesses=[min(static)] if static else list(gaps)
                for witness in witnesses:
                    key=(zero,None if static else (int(g['parent_rows'][witness]),int(case['transition'][witness])))
                    if key in seen:continue
                    seen.add(key);cuts.append(dict(zero_rows=zero,gap_rows=gaps,witness=witness,
                        unconditional=bool(static),axes=axes,exact_moment_identity_checked=True))
                    if len(cuts)>=maximum:break
                if len(cuts)>=maximum:break
            if len(cuts)>=maximum:break
        if len(cuts)>=maximum:break
    return cuts,dict(exact_cube_cuts=len(cuts),faces_scanned=faces,
        unconditional=sum(c['unconditional'] for c in cuts),maximum_cuts=maximum,
        only_current_domain_row_indices=True,Sidon_condition_imposed=False)


def check_cube_start(case,cuts,phase,selected,covered):
    chosen=set(map(int,np.asarray(selected)[covered]));rhs=required(case,phase)
    for cut in cuts:
        count=sum(row in chosen for row in cut['zero_rows'])
        wrong=1 if cut['unconditional'] else int(rhs[cut['witness']])
        if count+wrong>4:raise ValueError('exact feasible start violates a checked cube cut')


def native_any(case,seed_q,seed_phase,output,*,seconds=90,joint_phase=True,maximum_cuts=1024,acceptor=small_digit_accept):
    import gurobipy as gp
    if not 1<=seconds<=120 or type(joint_phase) is not bool:raise ValueError('bounded native portfolio required')
    started=time.monotonic();g=case['g'];n=g['core'];width=g['phase_matrix'].shape[1]
    if n not in (14,15) or width!=13:raise ValueError('finite validated14/15-coordinate geometry required')
    seed_phase=tuple(map(int,seed_phase))
    if len(seed_phase)!=width or any(p not in (0,1) for p in seed_phase):raise ValueError('aligned Boolean phase seed required')
    sq,rhs,groups,selected,covered,bump=feasible_coverage_start(case,seed_q,seed_phase)
    cuts,cut_audit=quadratic_cube_cuts(case,maximum=maximum_cuts)
    check_cube_start(case,cuts,seed_phase,selected,covered)
    semantic=g['matrix'].astype(float);invalid=case['case']['reduced']['invalid_matrix'].astype(float)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('native_unbounded_ANY_and_affine_phase',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.MIPFocus=1
            model.Params.PreSOS1BigM=0;model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            q=model.addMVar(semantic.shape[1],lb=-gp.GRB.INFINITY)
            phase=model.addMVar(width,vtype=gp.GRB.BINARY)
            if not joint_phase:phase.LB=seed_phase;phase.UB=seed_phase
            old_sum=g['phase_matrix'].astype(np.int64) @ np.asarray(seed_phase)+g['carry']
            upper=(g['phase_matrix'].sum(axis=1).astype(np.int64)+g['carry'])//2
            parity=model.addMVar(len(g['carry']),vtype=gp.GRB.BINARY)
            quotient=model.addMVar(len(g['carry']),vtype=gp.GRB.INTEGER,lb=0,ub=upper)
            model.addConstr(g['phase_matrix'].astype(float) @ phase+g['carry']==parity+2*quotient)
            model.addMConstr(semantic,q,gp.GRB.GREATER_EQUAL,np.zeros(len(semantic)))
            model.addMConstr(invalid,q,gp.GRB.GREATER_EQUAL,np.ones(len(invalid)))
            choose=model.addMVar(len(semantic),vtype=gp.GRB.BINARY)
            scalars=q.tolist();pvars=parity.tolist();zvars=choose.tolist()
            for row in range(len(semantic)):
                columns=np.flatnonzero(semantic[row])
                expression=gp.LinExpr(semantic[row,columns].tolist(),[scalars[j] for j in columns])
                parent_row=int(g['parent_rows'][row]);transition=int(case['transition'][row])
                model.addGenConstrIndicator(zvars[row],True,expression,gp.GRB.EQUAL,0)
                model.addGenConstrIndicator(pvars[parent_row],not bool(transition),expression,gp.GRB.GREATER_EQUAL,1)
                model.addConstr(zvars[row]<=pvars[parent_row] if transition else zvars[row]<=1-pvars[parent_row])
            for rows in case['groups'].values():model.addConstr(choose[rows].sum()<=1)
            for cut in cuts:
                lhs=choose[list(cut['zero_rows'])].sum()
                if cut['unconditional']:model.addConstr(lhs<=3)
                else:
                    witness=cut['witness'];p=pvars[int(g['parent_rows'][witness])]
                    wrong=1-p if case['transition'][witness] else p
                    model.addConstr(lhs+wrong<=4)
            q.Start=sq;phase.Start=seed_phase;parity.Start=old_sum%2;quotient.Start=old_sum//2
            cs=np.zeros(len(semantic));cs[selected[covered]]=1;choose.Start=cs
            phase.BranchPriority=20
            labels=np.zeros(len(semantic),dtype=np.int64)
            for k,rows in enumerate(case['groups'].values()):labels[rows]=k
            choose.BranchPriority=np.where(covered[labels],1,10)
            model.setObjective(choose.sum(),gp.GRB.MAXIMIZE)
            model.Params.TimeLimit=max(.1,seconds-(time.monotonic()-started));model.optimize()
            point=None;best=None;coverage=int(covered.sum());numeric_audit=False
            if model.SolCount:
                phase_values=np.asarray(phase.X);candidate_phase=tuple(map(int,np.rint(phase_values)))
                values=np.asarray(q.X);candidate_rhs=required(case,candidate_phase)
                energies=semantic @ values
                numeric_audit=(np.max(np.abs(phase_values-np.asarray(candidate_phase)))<1e-7 and
                    np.all(np.isfinite(values)) and np.all(energies>=candidate_rhs-1e-7) and
                    np.all(invalid @ values>=1-1e-7))
                if numeric_audit:
                    candidate_groups=[rows[candidate_rhs[rows]==0] for rows in case['groups'].values()]
                    candidate_rows=np.asarray([rows[np.argmin(energies[rows])] if len(rows) else -1 for rows in candidate_groups])
                    good=np.asarray([row>=0 and energies[row]<=1e-7 for row in candidate_rows])
                    coverage=int(good.sum());point=dict(phase=candidate_phase,numeric_coefficients=list(map(float,values)),
                        covered_groups=coverage,total_groups=len(candidate_groups),not_a_catalog_entry=True)
                    if np.all(good):best=acceptor(case,candidate_phase,values,candidate_rows)
            report=dict(format='cryptoqubo.smaller-digit-native-ANY.v1',
                status='verified_finite_lift' if best else 'no_verified_complete_leaf',modulus=1024,
                physical_variables=n,auxiliary_bits=0,joint_affine_phase_search=joint_phase,
                initial_numeric_covered_groups=int(covered.sum()),final_numeric_covered_groups=coverage,
                total_groups=len(case['groups']),numeric_candidate_full_care_audit_passed=bool(numeric_audit),
                numeric_status=int(model.Status),solutions=int(model.SolCount),nodes=float(model.NodeCount),
                numeric_objective=float(model.ObjVal) if model.SolCount else None,numeric_bound=float(model.ObjBound),
                best_numeric_candidate=point,exact_cube_cut_audit=cut_audit,constant_start_bump=bump,
                coefficient_envelope=None,zero_representatives_frozen=False,search_binaries_not_physical_variables=True,
                global_infeasibility_proved=False,uniform_linear_recurrence_proved=False,public_catalog_mutated=False,
                search_architecture='native_ANY_with_optional_affine_phase_and_checked_quadratic_cubes',
                repeated_digit_multiplier=case.get('repeated_digit_multiplier',1),new_digit_high_lift=case['d'],
                seconds=time.monotonic()-started)
            if best:report['best_certificate']=best
    atomic_json(output,report)
    print({k:report[k] for k in ('status','initial_numeric_covered_groups','final_numeric_covered_groups','seconds')},flush=True)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--closeout',type=Path,required=True);parser.add_argument('--parent',choices=('standard','class_07'),default='standard')
    parser.add_argument('--portfolio',type=Path);parser.add_argument('--seconds',type=float,default=90)
    parser.add_argument('--fixed-phase',action='store_true');parser.add_argument('--maximum-cuts',type=int,default=1024)
    parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    closeout=json.loads(args.closeout.read_text())
    seed=next(s for s in closeout['incomplete_integer_seeds'] if s['parent']==args.parent)
    if not seed['integer_seed_recovered']:raise ValueError('exact partial seed required')
    parent=(compile_shared_inverse_leaf(512) if args.parent=='standard' else
        json.loads(args.portfolio.read_text())['representatives'][7]['certificate'])
    phase=tuple(seed['decoder']['affine_high_lift_phase'])
    case=make_small_digit_case(parent,multiplier=seed['decoder']['repeated_digit_multiplier'],d=seed['decoder']['new_digit_high_lift'])
    report=native_any(case,seed['coefficients'],phase,args.output,seconds=args.seconds,
        joint_phase=not args.fixed_phase,maximum_cuts=args.maximum_cuts)

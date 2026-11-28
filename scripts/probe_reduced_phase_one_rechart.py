"""Exact zero elimination + bounded standard Phase-I LP for radix feasibility.

Q=N*a spans the FULL rational kernel of the required zero equations.
Minimize t in[0,1] subject to E(w)+t>=invalid(w). The explicit point
a=0,t=1 is feasible; the objective is bounded. No coefficient cap exists.
t is a continuous SEARCH slack, never a physical QUBO auxiliary.
Only integer whole-cube/COPY proofs can export a complete leaf.
"""
from pathlib import Path
import argparse,hashlib,json,math,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_collective_rechart_teacher import exact_zero_parameterization
from scripts.polish_streaming_fixed_leaf import features,atomic_json,common_denominator_candidates
from scripts.search_modular_transversal_pivots import optimize_lp_with_budget
from scripts.search_routed_copy_inverse_leaf import rows,HalfCubeOracle
from scripts.polish_promoted_carry_core import copy_objective_shift
from scripts.recover_quarter_farkas_kernel import recover
from scripts.search_counted_half_state_merges import replay_farkas
from scripts.audit_joint_collective_incumbent import prefix_coverage
from scripts.recover_positive_gap_alias_chart import rational_kernel_candidate
from scripts.polish_projected_six_star_core import export_audited_core


def original_dual_proposal(Z,kernel,words,F,dual):
    chosen=kernel['independent_row_indices'];pivots=kernel['pivot_columns']
    moment=F.astype(float).T@dual;A=Z[list(chosen)][:,list(pivots)].astype(float).T
    try:mu=np.linalg.solve(A,-moment[list(pivots)])
    except np.linalg.LinAlgError:mu=np.linalg.lstsq(A,-moment[list(pivots)],rcond=None)[0]
    return dict(inequality_word_duals=[(int(w),float(v)) for w,v in zip(words,dual) if abs(v)>1e-9],
        zero_word_duals=[(int(chosen[i]),float(v)) for i,v in enumerate(mu) if abs(v)>1e-9])


def integer_recovery_candidates(point,Z,near,width,deadline):
    """Try coarse recoveries first, but do not suppress finer ones if they fail."""
    seen=set()
    for index,candidate in enumerate(common_denominator_candidates(point,Z,maximum=100000,denominator_limit=64)):
        if index>=4:break
        candidate=tuple(candidate)
        if candidate not in seen:
            seen.add(candidate);yield candidate,dict(method='common_denominator',index=index)
    for grid in (256,4096,65536):
        if deadline-time.monotonic()<3:break
        try:candidate,proof=rational_kernel_candidate(point,near,width,grid)
        except ValueError:continue
        candidate=tuple(candidate)
        if candidate not in seen:
            seen.add(candidate);yield candidate,dict(method='exact_zero_kernel_grid',grid=grid,projection=proof)


def run(source,output,*,case_index=0,seconds=30,lp_method=1,full_cube=False,prove_negatives=True,
        initial_constraint_words=(),counted_export=True,numeric_only=False,coefficient_screen=None):
    import gurobipy as gp
    if not 10<=seconds<=150 or lp_method not in (0,1,2):raise ValueError('finite reduced Phase-I budget required')
    if coefficient_screen is not None and (type(coefficient_screen) is not int or not 1<=coefficient_screen<=64):
        raise ValueError('finite optional numeric coefficient target required')
    started=time.monotonic();deadline=started+seconds;data=json.loads(source.read_text());record=data['cases'][case_index];case=record['case'];n=case['width']
    if record.get('exact_proof') is not None:raise ValueError('do not repeat an exactly excluded teacher')
    _,Z=features(case['selected'],n);Z=Z.astype(np.int64);N,summary,kernel=exact_zero_parameterization(Z)
    placeholder=N.shape[1]==0
    if placeholder:N=np.zeros((len(N),1))
    known=set(case['selected'])|{w^(1<<i) for w in case['selected'] for i in range(n)}
    if len(initial_constraint_words)>30000 or any(type(w) is not int or not 0<=w<1<<n for w in initial_constraint_words):
        raise ValueError('bounded supplemental native inequality words required')
    known.update(initial_constraint_words)
    trace=[];pending=[];report=dict(format='cryptoqubo.exact-kernel-phase-one-rechart.v1',status='phase_I_search',
        source=source.as_posix(),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),case_id=record['id'],case=case,
        target_counted_variables=record['target_counted_variables'],source_face_sha256=data['source_face_sha256'],
        exact_zero_parameterization=summary,lp_method=lp_method,full_cube_requested=bool(full_cube),
        explicit_phase_I_primal='all kernel parameters zero, violation=1, norm radius=1 when present',
        phase_I_objective_range=[0,1],continuous_search_slack_NOT_QUBO_auxiliary=True,
        fixed_placeholder_for_zero_dimensional_kernel=placeholder,physical_auxiliary_bits=0,
        coefficient_cap_NOT_imposed=True,trace=trace,pending_integer_points=pending,public_catalog_mutated=False)
    report.update(numeric_only=bool(numeric_only),coefficient_screen=coefficient_screen,
        numeric_screen_is_NOT_an_exact_infeasibility_certificate=True)
    report.update(supplemental_global_inequality_words=len(initial_constraint_words),counted_export_requested=bool(counted_export))
    def save():report.update(seconds=time.monotonic()-started,known_constraint_words=sorted(known));atomic_json(output,report)
    save();checker=HalfCubeOracle(case);shift=copy_objective_shift(case)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('exact_kernel_bounded_phase_I',env=env) as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=1.;model.Params.Method=lp_method
            model.Params.DualReductions=0;model.Params.FeasibilityTol=1e-9;model.Params.OptimalityTol=1e-9
            if lp_method==2:model.Params.Crossover=1;model.Params.BarConvTol=1e-9
            free=model.addMVar(N.shape[1],lb=0 if placeholder else -gp.GRB.INFINITY,ub=0 if placeholder else gp.GRB.INFINITY)
            violation=model.addVar(lb=0,ub=1);radius=None;q=N@free;blocks=[];active=set()
            def add(words):
                fresh=sorted(set(map(int,words))-active)
                if not fresh:return 0
                active.update(fresh);known.update(fresh);_,F,h=rows(case,fresh);G=F.astype(float)@N
                if np.any((h!=0)&(h!=1)):raise ValueError('Phase-I explicit primal needs Boolean semantic bounds')
                c=model.addConstr(G@free+violation>=h.astype(float));blocks.append((fresh,F,h,c));return len(fresh)
            add(known);free.Start=np.zeros(N.shape[1]);violation.Start=1
            for iteration in range(40):
                if deadline-time.monotonic()<2:break
                violation.LB=0;violation.UB=1;model.setObjective(violation)
                calls=optimize_lp_with_budget(model,deadline-1,time_limit_status=gp.GRB.TIME_LIMIT,quantum=5)
                row=dict(iteration=iteration,phase_I_calls=calls,status=int(model.Status),solutions=int(model.SolCount),
                    active_rows=len(active),phase_I_solver_seconds=float(model.Runtime));trace.append(row);save()
                if not model.SolCount:
                    report['status']='numeric_failure_or_timeout_on_explicitly_feasible_phase_I';break
                row['phase_I_violation']=float(violation.X);row['numeric_phase_I_coefficients']=(N@free.X).tolist();save()
                if violation.X>1e-7:
                    if model.Status!=gp.GRB.OPTIMAL:report['status']='phase_I_positive_incumbent_NOT_infeasibility';break
                    report['status']='positive_phase_I_optimum_NOT_exact_proof'
                    if prove_negatives:
                        words=[w for ws,*_ in blocks for w in ws];F=np.vstack([F for _,F,_,_ in blocks])
                        dual=np.concatenate([np.asarray(c.Pi) for *_,c in blocks])
                        proposal=original_dual_proposal(Z,kernel,words,F,dual)
                        proposal['zero_word_duals']=[(int(case['selected'][i]),v) for i,v in proposal['zero_word_duals']]
                        report['numeric_phase_I_dual_proposal']=proposal;save()
                        proof,attempts=recover(case,proposal,maximum_width=25,maximum_support=384)
                        report['exact_dual_kernel_attempts']=attempts
                        if proof is not None:report.update(status='exact_fixed_teacher_infeasible',exact_proof=proof,independent_scalar_replay=replay_farkas(case,proof))
                    save();break
                if not full_cube:
                    report.update(status='sampled_phase_I_zero_NOT_QUBO',numeric_sampled_coefficients=(N@free.X).tolist(),
                        whole_cube_and_integer_and_counted_proof_STILL_REQUIRED=True);save();break
                violation.LB=0;violation.UB=0
                if radius is None:
                    radius=model.addVar(lb=0);model.addConstr(q+shift<=radius);model.addConstr(q+shift>=-radius)
                model.setObjective(radius)
                row['norm_calls']=optimize_lp_with_budget(model,deadline-1,time_limit_status=gp.GRB.TIME_LIMIT,quantum=5)
                if not model.SolCount:row['norm_unresolved_status']=int(model.Status);save();continue
                row['sampled_numeric_COPY_radius']=float(radius.X)
                if (coefficient_screen is not None and model.Status==gp.GRB.OPTIMAL
                        and radius.X>coefficient_screen+1e-7):
                    report.update(status='sampled_numeric_coefficient_floor_above_target_NOT_exact',
                        sampled_numeric_coefficient_floor=float(radius.X));save();break
                point=N@free.X;row['numeric_norm_coefficients']=point.tolist();save()
                bad,audit=checker.scan(point,deadline=deadline,diverse_prefixes=True,collect_near_zeros=True);row['cube_audit']=audit;save()
                if bad is None:break
                if bad:
                    row['bad_words']=list(map(int,bad));row['new_cuts']=add(bad);save()
                    if not row['new_cuts']:break
                    continue
                coverage=prefix_coverage(case,audit['numeric_near_zero_words'])
                if coverage['missing']:raise ValueError('actual numeric zero set lost complete source coverage')
                normalized=point/audit['minimum_invalid_energy'];near=sorted(set(audit['numeric_near_zero_words'])|set(case['selected']))
                report.update(status='complete_numeric_phase_I_chart_NOT_integer_certificate',numeric_unit_gap_point=normalized.tolist(),
                    numeric_near_zero_words=near,numeric_cube_audit=audit,numeric_coverage=coverage)
                save()
                if numeric_only:break
                for candidate,recovery in integer_recovery_candidates(normalized,Z,near,n,deadline):
                    if deadline-time.monotonic()<2:break
                    attempt=dict(coefficients=candidate,status='pending_integer_cube',recovery=recovery);pending.append(attempt);save()
                    failed,exact=checker.scan(candidate,exact=True,deadline=deadline);attempt.update(status=exact['status'],audit=exact);save()
                    if failed is None:break
                    if failed or exact['status']!='verified':continue
                    actual=prefix_coverage(case,exact['all_zero_words'])
                    if actual['missing']:continue
                    if not counted_export:
                        report.update(status='verified_integer_native_chart_NOT_counted_export',best_core_coefficients=candidate,
                            exact_native_audit=exact,selected_zero_words=tuple(actual['selected']),native_coverage=actual)
                        save();break
                    leaf,physical=export_audited_core(dict(case,selected=tuple(actual['selected'])),candidate,exact)
                    report.update(status='verified_finite_reduced_phase_I_QUBO',best_core_coefficients=candidate,shared_leaf=leaf,
                        disjoint_leaf=physical,selected_zero_words=tuple(actual['selected']),independent_publication_replay_STILL_REQUIRED=True);save();break
                break
    if report['status']=='phase_I_search':report['status']='reduced_phase_I_unresolved'
    save();print(dict(status=report['status'],seconds=report['seconds'],kernel=summary),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--case-index',type=int,default=0);p.add_argument('--seconds',type=float,default=30);p.add_argument('--lp-method',type=int,default=1)
    p.add_argument('--full-cube',action='store_true');p.add_argument('--numeric-negatives',action='store_true')
    p.add_argument('--numeric-only',action='store_true');p.add_argument('--coefficient-screen',type=int);a=p.parse_args()
    run(a.source,a.output,case_index=a.case_index,seconds=a.seconds,lp_method=a.lp_method,
        full_cube=a.full_cube,prove_negatives=not a.numeric_negatives,
        numeric_only=a.numeric_only,coefficient_screen=a.coefficient_screen)

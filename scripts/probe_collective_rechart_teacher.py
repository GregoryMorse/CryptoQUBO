"""Unbounded LP feasibility of a state-retiring rechart's partial teacher.

This asks a necessary question BEFORE choosing the missing fiber aliases or
integer coefficients. Exact Farkas certificates use only semantic bounds and
retained zero rows. A positive partial answer is NOT a complete modular leaf.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.search_routed_copy_inverse_leaf import rows,HalfCubeOracle
from scripts.search_counted_half_state_merges import recover_farkas,replay_farkas
from scripts.search_modular_transversal_pivots import optimize_lp_with_budget
from scripts.polish_promoted_carry_core import copy_objective_shift
from scripts.probe_positive_zero_face_pivot import right_prefix_axes,fiber_aliases
from scripts.audit_joint_collective_incumbent import prefix_coverage
from scripts.polish_streaming_fixed_leaf import common_denominator_candidates
from scripts.recover_positive_gap_alias_chart import rational_kernel_candidate
from scripts.polish_projected_six_star_core import export_audited_core
from scripts.recover_quarter_farkas_kernel import recover as recover_sparse_support
from scripts.analyze_collective_alias_quotient import exact_row_quotient


def exact_zero_parameterization(Z):
    """Full rational kernel, not a numerical nullspace or restricted gadget.

    RREF pivots are certified exactly by exact_row_quotient. Every original
    zero equation is replayed on the integer numerator kernel. Free rows
    are a nonzero diagonal, proving the parameterization loses no solution.
    """
    Z=np.asarray(Z,dtype=np.int64);d=Z.shape[1]
    proof=exact_row_quotient(Z,np.zeros((0,d),dtype=np.int64))
    free=proof['free_columns'];pivots=proof['pivot_columns'];D=proof['denominator']
    maximum=max([abs(D),*(abs(v) for row in proof['integer_reduced_rows'] for v in row)])
    dtype=np.int64 if maximum*d<1<<61 else object
    numerator=np.zeros((d,len(free)),dtype=dtype)
    for j,axis in enumerate(free):numerator[axis,j]=D
    for row,axis in zip(proof['integer_reduced_rows'],pivots):
        for j,f in enumerate(free):numerator[axis,j]=-row[f]
    if np.any(Z.astype(dtype)@numerator):raise ValueError('exact kernel lost a required zero equation')
    # NumPy may promote float-array / Python-bigint to OBJECT when D exceeds
    # int64, making isfinite fail despite perfectly moderate rational entries.
    # D is already guarded to512bits by exact_row_quotient, so float(D) is safe.
    matrix=np.asarray(numerator,dtype=float)/float(D)
    if not np.all(np.isfinite(matrix)) or np.max(np.abs(matrix),initial=0)>1e10:
        raise ValueError('finite parameterization coefficient guard exceeded; not an infeasibility claim')
    summary=dict(original_real_coefficients=d,zero_rows=len(Z),exact_zero_rank=len(pivots),
        free_real_coefficients=len(free),rref_denominator=D,integer_kernel_maximum_absolute_value=maximum,
        all_zero_rows_annihilated_exactly=True,free_rows_nonzero_diagonal=True,
        kernel_sha256=hashlib.sha256(json.dumps(numerator.tolist()).encode()).hexdigest())
    return matrix,summary,proof


def missing_pair_domains(case):
    """Complete native left-only choices for all absent complementary prefixes."""
    axes=right_prefix_axes(case);right_mask=sum(1<<i for i in axes);n=case['width'];mask=(1<<n)-1
    present={w&right_mask for w in case['selected']};missing=[]
    for digits in range(1<<len(axes)):
        word=sum((digits>>j&1)<<i for j,i in enumerate(axes))
        if word not in present:missing.append(word)
    if any((right_mask^w) not in missing for w in missing):raise ValueError('missing prefix set is not complementary')
    representatives=[w for w in missing if w<(right_mask^w)];domains=[]
    for word in representatives:
        aliases,_y=fiber_aliases(case,word);domain=tuple(map(int,aliases))
        if not domain:raise ValueError('recharted radix cannot cover an absent inverse prefix')
        if any(a&right_mask!=word for a in domain):raise ValueError('fiber enumerator changed right digits')
        for a in domain:
            other=mask^a
            x=(case['left_offset']+sum(v*(other>>i&1) for i,v in enumerate(case['left_weights'])))%case['modulus']
            y=(case['right_offset']+sum(v*(other>>i&1) for i,v in enumerate(case['right_weights'])))%case['modulus']
            if x*y%case['modulus']!=1:raise ValueError('complement is not an inverse alias')
        domains.append(domain)
    return representatives,domains


def run(source,output,*,seconds=90,case_index=0,sampled_first_only=False,lp_method=1,skip_negative_proof=False,
        eliminate_zero_equalities=False):
    import gurobipy as gp
    if not 10<=seconds<=150 or lp_method not in (1,2) or skip_negative_proof and not sampled_first_only:
        raise ValueError('finite LP-first discovery budget required; numeric-only negatives allowed in discovery stage only')
    started=time.monotonic();deadline=started+seconds;data=json.loads(source.read_text())
    if data['status'] not in ('finite_rechart_screen_complete','bounded_old_cell_rechart_census_complete','bounded_paired_root_census_complete'):
        raise ValueError('completed finite rechart screen required')
    record=data['cases'][case_index];case=record['case'];n=case['width'];mask=(1<<n)-1
    if record['exact_proof'] is not None or not 1<=n<=25:raise ValueError('a bounded screen survivor is required')
    representatives,domains=missing_pair_domains(case)
    _,Z=features(case['selected'],n);Z=Z.astype(np.int64);checker=HalfCubeOracle(case);shift=copy_objective_shift(case)
    representation=kernel_summary=kernel_proof=None
    if eliminate_zero_equalities:representation,kernel_summary,kernel_proof=exact_zero_parameterization(Z)
    known=set(case['selected'])|{w^(1<<i) for w in case['selected'] for i in range(n)}
    known.update(w for domain in domains for a in domain for w in (a,mask^a))
    trace=[];pending=[];report=dict(format='cryptoqubo.collective-rechart-partial-teacher-LP.v1',status='unrestricted_real_search',
        source=source.as_posix(),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),case_id=record['id'],case=case,
        target_counted_variables=record['target_counted_variables'],missing_pair_representatives=representatives,
        complete_missing_pair_domains=domains,trace=trace,pending_integer_points=pending,
        public_catalog_mutated=False,partial_teacher_NOT_complete_inverse_encoding=True,
        coefficient_cap_NOT_imposed=True,uniform_compiler_and_global_infeasibility_NOT_claimed=True,
        sampled_first_only=bool(sampled_first_only),lp_method=lp_method,skip_negative_proof=bool(skip_negative_proof),
        exact_zero_parameterization=kernel_summary)
    def save():report.update(seconds=time.monotonic()-started,known_constraint_words=sorted(known));atomic_json(output,report)
    save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('unbounded_recharted_partial_teacher',env=env) as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=1.
            model.Params.Method=lp_method;model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
            if lp_method==2:model.Params.Crossover=0;model.Params.BarConvTol=1e-9
            model.Params.FeasibilityTol=1e-9;model.Params.OptimalityTol=1e-9
            variables=model.addMVar(Z.shape[1] if representation is None else representation.shape[1],lb=-gp.GRB.INFINITY,obj=0.)
            q=variables if representation is None else representation@variables
            zeros=model.addMConstr(Z.astype(float),variables,gp.GRB.EQUAL,np.zeros(len(Z))) if representation is None else None
            model.setObjective(0.)
            model.update();report['feasibility_objective_exactly_zero']=bool(np.all(np.asarray(variables.Obj)==0) and model.ObjCon==0)
            if not report['feasibility_objective_exactly_zero']:raise ValueError('feasibility objective was unexpectedly nonzero')
            blocks=[];active=set();radius=None;envelope=[]
            def add(words):
                fresh=sorted(set(map(int,words))-active)
                if not fresh:return 0
                active.update(fresh);known.update(fresh);_,F,h=rows(case,fresh)
                G=F.astype(float) if representation is None else F.astype(float)@representation
                c=model.addMConstr(G,variables,gp.GRB.GREATER_EQUAL,h.astype(float));blocks.append((fresh,F,h,c));return len(fresh)
            add(known)
            for iteration in range(45):
                if deadline-time.monotonic()<2:break
                calls=optimize_lp_with_budget(model,deadline-1,time_limit_status=gp.GRB.TIME_LIMIT,quantum=5)
                row=dict(iteration=iteration,calls=calls,numeric_status=int(model.Status),solutions=int(model.SolCount),
                    active_rows=len(active),numeric_solver_seconds=float(model.Runtime));trace.append(row);save()
                if model.Status==gp.GRB.UNBOUNDED:
                    # Both the initial zero objective and a nonnegative norm
                    # objective are bounded below. Do not turn this numerical
                    # solver outcome into a mathematical negative decision.
                    report['status']='numeric_unbounded_bounded_objective_NOT_proof';save();return report
                if skip_negative_proof and model.Status in (gp.GRB.INFEASIBLE,gp.GRB.INF_OR_UNBD):
                    report['status']='numeric_negative_NOT_exact_proof';save();return report
                if model.Status==gp.GRB.INFEASIBLE:
                    if lp_method==2:
                        # Barrier feasibility is the discovery instrument;
                        # exact negatives still require a simplex ray plus
                        # independent integer moment replay.
                        model.Params.Method=1
                        optimize_lp_with_budget(model,deadline-1,time_limit_status=gp.GRB.TIME_LIMIT,quantum=5)
                        row['simplex_ray_confirmation_status']=int(model.Status)
                        if model.Status!=gp.GRB.INFEASIBLE:break
                    if radius is not None:
                        for c in envelope:model.remove(c)
                        model.remove(radius);radius=None;model.setObjective(0);model.update()
                        optimize_lp_with_budget(model,deadline-1,time_limit_status=gp.GRB.TIME_LIMIT,quantum=5)
                        row['unbounded_confirmation_status']=int(model.Status)
                        if model.Status!=gp.GRB.INFEASIBLE:break
                    words=[w for ws,*_ in blocks for w in ws];F=np.vstack([F for _,F,_,_ in blocks]);h=np.concatenate([h for _,_,h,_ in blocks])
                    dual=np.concatenate([np.asarray(c.FarkasDual) for *_,c in blocks])
                    if zeros is not None:dualZ=np.asarray(zeros.FarkasDual)
                    else:
                        chosen=kernel_proof['independent_row_indices'];pivots=kernel_proof['pivot_columns']
                        moment=F.astype(float).T@dual;A=Z[list(chosen)][:,list(pivots)].astype(float).T
                        try:mu=np.linalg.solve(A,-moment[list(pivots)])
                        except np.linalg.LinAlgError:mu=np.linalg.lstsq(A,-moment[list(pivots)],rcond=None)[0]
                        dualZ=np.zeros(len(Z));dualZ[list(chosen)]=mu
                    report['numeric_Farkas_proposal']=dict(inequality_word_duals=[(int(w),float(v)) for w,v in zip(words,dual) if abs(v)>1e-10],
                        zero_word_duals=[(int(w),float(v)) for w,v in zip(case['selected'],dualZ) if abs(v)>1e-10],NOT_an_exact_certificate=True)
                    save();before=time.monotonic()
                    # A sparse basic ray normally has a one-dimensional exact
                    # support kernel. Recover it before thousands of numeric
                    # scale/round attempts; all moment/sign/semantic gates stay.
                    proof,attempts=recover_sparse_support(case,report['numeric_Farkas_proposal'],maximum_width=25,
                        maximum_support=384 if representation is not None else 256)
                    report['exact_support_kernel_attempts']=attempts
                    if proof is None:proof=recover_farkas(case,words,F,h,Z,dual,dualZ,deadline=deadline)
                    report['exact_recovery_seconds']=time.monotonic()-before
                    if proof is not None:
                        report.update(status='exact_retained_rechart_teacher_infeasible',exact_proof=proof,independent_scalar_replay=replay_farkas(case,proof))
                    else:report['status']='numeric_infeasible_exact_recovery_unresolved'
                    save();return report
                if not model.SolCount:break
                point=variables.X.copy() if representation is None else representation@variables.X
                row['numeric_coefficients']=point.tolist();save()
                if sampled_first_only:
                    report.update(status='sampled_real_master_feasible_NOT_QUBO',
                        source_face_sha256=data['source_face_sha256'],
                        whole_cube_and_integer_and_counted_proof_STILL_REQUIRED=True)
                    save();return report
                if radius is None:
                    radius=model.addVar(lb=0);envelope=[model.addConstr(q+shift<=radius),model.addConstr(q+shift>=-radius)]
                    model.setObjective(radius);continue
                bad,audit=checker.scan(point,deadline=deadline,diverse_prefixes=True,collect_near_zeros=True)
                row['cube_audit']=audit;save()
                if bad is None:break
                # A strictly positive GLOBAL gap may be rescaled; retain it
                # even if it has not reached the unit-gap LP normalization.
                if audit['minimum_energy']>=-1e-8 and audit['minimum_invalid_energy']>1e-7:
                    normalized=point/float(audit['minimum_invalid_energy'])
                    near=sorted(set(audit['numeric_near_zero_words'])|set(case['selected']))
                    coverage=prefix_coverage(case,near)
                    report.update(status='global_positive_numeric_partial_teacher_NOT_integer_certificate',
                        numeric_positive_gap_point=point.tolist(),numeric_unit_gap_point=normalized.tolist(),
                        numeric_assembled_maxQ_over_gap=float(np.max(np.abs(normalized+shift))),
                        numeric_near_zero_coverage=coverage,actual_numeric_cube_audit=audit,
                        numeric_near_zero_words=near)
                    report['source_face_sha256']=data['source_face_sha256']
                    if not coverage['missing'] and deadline-time.monotonic()>3:
                        trials=list(common_denominator_candidates(normalized,Z,maximum=100000,denominator_limit=64))[:4]
                        if not trials:
                            try:trials=[rational_kernel_candidate(normalized,near,n,256)[0]]
                            except ValueError as exc:report['integer_recovery_guard']=str(exc)
                        for trial in trials:
                            if deadline-time.monotonic()<2:break
                            attempt=dict(coefficients=trial,status='pending_exact_full_cube');pending.append(attempt);save()
                            bad_integer,exact=checker.scan(trial,exact=True,deadline=deadline);attempt.update(status=exact['status'],audit=exact);save()
                            if bad_integer is None:break
                            if bad_integer or exact['status']!='verified':continue
                            actual=prefix_coverage(case,exact['all_zero_words'])
                            if actual['missing']:continue
                            leaf,physical=export_audited_core(dict(case,selected=tuple(actual['selected'])),trial,exact)
                            report.update(status='verified_finite_state_retired_teacher_QUBO',best_core_coefficients=trial,
                                shared_leaf=leaf,disjoint_leaf=physical,selected_zero_words=tuple(actual['selected']),
                                publication_independent_replay_STILL_REQUIRED=True)
                            break
                    save();return report
                if not bad:raise ValueError('unit-gap full cube passed without a positive invalid gap')
                row['bad_words']=list(map(int,bad));row['new_cuts']=add(bad);save()
                if not row['new_cuts']:break
    report['status']='partial_rechart_LP_unresolved';save()
    print(dict(status=report['status'],iterations=len(trace),seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=90);p.add_argument('--case-index',type=int,default=0)
    p.add_argument('--sampled-first-only',action='store_true');p.add_argument('--lp-method',type=int,default=1)
    p.add_argument('--skip-negative-proof',action='store_true');p.add_argument('--eliminate-zero-equalities',action='store_true');a=p.parse_args()
    run(a.source,a.output,seconds=a.seconds,case_index=a.case_index,sampled_first_only=a.sampled_first_only,
        lp_method=a.lp_method,skip_negative_proof=a.skip_negative_proof,eliminate_zero_equalities=a.eliminate_zero_equalities)

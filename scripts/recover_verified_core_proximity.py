"""Find small INTEGER coefficients near a complete fixed-chart LP relaxation.

The LP guides a finite coefficient box; it is never a certificate. Start from
an independently proved source, keep all required zero rows, recompute every
semantic inequality, and audit every proposed integer on its entire cube.
The actual COPY/offset shift is included in the coefficient cap. No catalog
writes or global optimality/infeasibility claims occur in this search lane.
An optional independently replayed dual imposes a necessary weighted integer
energy-slack budget. --full-box removes the local proximity restriction;
the bound and the final integer cube still provide separate evidence.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.search_port_root_master import load_case
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle,rows
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.polish_promoted_carry_core import copy_objective_shift,assembled_score
from scripts.polish_projected_six_star_core import export_audited_core


def proximity_box(point,shift,cap,radius):
    point=np.asarray(point,dtype=float);shift=np.asarray(shift,dtype=np.int64)
    if (point.shape!=shift.shape or not np.all(np.isfinite(point)) or type(cap) is not int or not 2<=cap<=10000
            or type(radius) is not int or not 0<=radius<=16):raise ValueError('finite aligned proximity box required')
    lower=np.maximum(-cap-shift,np.floor(point).astype(np.int64)-radius)
    upper=np.minimum(cap-shift,np.ceil(point).astype(np.int64)+radius)
    if np.any(lower>upper):raise ValueError('empty proximity box; not a global infeasibility claim')
    return lower,upper


def proximity_center(prior):
    if 'numeric_unit_gap_point' in prior:return prior['numeric_unit_gap_point'],'complete_LP_heuristic'
    if (prior.get('status')=='verified_integer_counted_coefficient_improvement_REQUIRES_independent_replay'
            and prior.get('best_core_coefficients') and all(type(v) is int for v in prior['best_core_coefficients'])):
        return prior['best_core_coefficients'],'integer_incumbent_heuristic'
    raise ValueError('complete LP or integer incumbent required as proximity heuristic')


def dual_slack_budget(certificate,cap):
    budget=cap*certificate['weighted_coefficient_l1']-certificate['shifted_rhs']
    if type(budget) is not int or budget<0:raise ValueError('coefficient cap already excluded by the exact dual certificate')
    bounds=tuple((w,budget//weight) for w,weight in certificate['inequality_word_weights'] if weight)
    return budget,bounds


def dual_coefficient_face_bounds(certificate,cap):
    """Necessary integer distances from the signed coefficient box faces."""
    budget=cap*certificate['weighted_coefficient_l1']-certificate['shifted_rhs']
    if type(budget) is not int or budget<0:raise ValueError('cap excluded by exact dual')
    return tuple((j,1 if v>0 else -1,cap-budget//abs(v))
                 for j,v in enumerate(certificate['weighted_coefficients']) if v)


def run(reference,relaxation,output,*,seconds=100,scale=2.,radius=2,cap=26,dual_bound=None,full_box=False):
    import gurobipy as gp
    if not 10<=seconds<=150 or not 1<=scale<=4:raise ValueError('finite integer recovery budget required')
    started=time.monotonic();deadline=started+seconds;case,old=load_case(reference);prior=json.loads(relaxation.read_text())
    if prior['case']!=case:raise ValueError('matching fixed-chart proximity center required')
    center,center_kind=proximity_center(prior)
    checker=HalfCubeOracle(case);bad,source_audit=checker.scan(old,exact=True)
    if bad or source_audit['status']!='verified':raise ValueError('source integer cube failed')
    if not set(case['selected'])<=set(source_audit['all_zero_words']):raise ValueError('source proof omits required witnesses')
    shift=copy_objective_shift(case);baseline=assembled_score(old,shift)
    if cap>=baseline[0]:raise ValueError('this lane must target a strict counted coefficient improvement')
    point=scale*np.asarray(center,dtype=float);lower,upper=proximity_box(point,shift,cap,radius)
    if full_box:lower=-cap-shift;upper=cap-shift
    _,Z=features(case['selected'],case['width']);Z=Z.astype(np.int64)
    known=set(prior['known_constraint_words']);active=set();trace=[];pending=[]
    if len(known)>50000 or any(type(w) is not int or not 0<=w<1<<case['width'] for w in known):
        raise ValueError('bounded native semantic counterexamples required')
    report=dict(format='cryptoqubo.verified-core-integer-proximity.v1',status='searching',case=case,
        reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),relaxation_sha256=hashlib.sha256(relaxation.read_bytes()).hexdigest(),
        source_face_sha256=prior['source_face_sha256'],baseline_moving_score=baseline,cap=cap,scale=scale,radius=radius,
        lower_bounds=lower.tolist(),upper_bounds=upper.tolist(),source_integer_audit=source_audit,
        center_kind=center_kind,
        whole_coefficient_box_not_local_neighborhood=bool(full_box),
        trace=trace,pending_integer_points=pending,actual_COPY_shift_included=True,
        public_catalog_mutated=False,global_optimality_or_infeasibility_proved=False,uniform_linear_compiler_proved=False)
    def save():report.update(seconds=time.monotonic()-started,known_constraint_words=sorted(known));atomic_json(output,report)
    save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('small_integer_fixed_chart_recovery',env=env) as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=1.
            model.Params.Method=1;model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            model.Params.MIPFocus=1;model.Params.Heuristics=.5;model.Params.SolutionLimit=1
            q=model.addMVar(len(old),lb=lower,ub=upper,vtype=gp.GRB.INTEGER)
            hint=np.clip(np.rint(point),lower,upper);q.Start=hint;q.VarHintVal=hint
            model.addConstr(Z.astype(float)@q==0)
            if dual_bound is not None:
                from scripts.certify_counted_core_coefficient_bound import replay
                from scripts.polish_promoted_carry_core import load_source
                bound=json.loads(dual_bound.read_text());check=replay(bound)
                bound_case,_=load_source(json.loads(Path(bound['source_report']).read_text()))
                bound_case.pop('seed',None)
                if bound_case!=case:raise ValueError('dual certificate belongs to a different witness/decoder chart')
                cert=bound['integer_certificate'];budget,slack_bounds=dual_slack_budget(cert,cap)
                words=[w for w,_ in cert['inequality_word_weights']];weights=np.asarray([v for _,v in cert['inequality_word_weights']],dtype=np.int64)
                _,dualF,dualh=rows(case,words);slack=dualF.astype(float)@q-dualh.astype(float)
                model.addConstr(slack>=0);model.addConstr(weights.astype(float)@slack<=budget)
                model.addConstr(slack<=np.asarray([budget//int(w) for w in weights],dtype=float))
                face_bounds=dual_coefficient_face_bounds(cert,cap)
                for j,sign,face in face_bounds:
                    model.addConstr(sign*(q[j]+int(shift[j]))>=face)
                if budget==0:
                    for j,v in enumerate(cert['weighted_coefficients']):
                        if v:model.addConstr(q[j]+int(shift[j])==(cap if v>0 else -cap))
                report.update(exact_dual_bound_replay=check,dual_slack_budget=budget,
                    dual_energy_slack_bounds=slack_bounds,dual_bound_sha256=hashlib.sha256(dual_bound.read_bytes()).hexdigest())
                report['dual_integer_coefficient_face_bounds']=face_bounds
                save()
            distance=model.addMVar(len(old),lb=0);model.addConstr(distance>=q-point);model.addConstr(distance>=point-q)
            model.setObjective(distance.sum())
            def add(words):
                fresh=sorted(set(map(int,words))-active)
                if not fresh:return 0
                active.update(fresh);known.update(fresh);_,F,h=rows(case,fresh)
                model.addConstr(F.astype(float)@q>=h.astype(float));return len(fresh)
            add(known)
            for iteration in range(40):
                remaining=deadline-time.monotonic()
                if remaining<3:report['status']='finite_deadline_NOT_infeasibility';break
                model.Params.TimeLimit=min(10,remaining-2);model.optimize()
                step=dict(iteration=iteration,solver_status=int(model.Status),solutions=int(model.SolCount),active_rows=len(active));trace.append(step);save()
                if not model.SolCount:
                    if model.Status==gp.GRB.INFEASIBLE:
                        report['status']='solver_restricted_proximity_box_infeasible_NO_external_certificate';break
                    continue
                candidate=tuple(map(int,np.rint(q.X)))
                if np.any(Z@np.asarray(candidate,dtype=np.int64)) or assembled_score(candidate,shift)[0]>cap:
                    raise ValueError('rounded integer violates exact zero equations or counted cap')
                proposal=dict(coefficients=candidate,status='pending_exact_cube');pending.append(proposal);save()
                bad,audit=checker.scan(candidate,exact=True,deadline=deadline);proposal.update(status=audit['status'],audit=audit);save()
                if bad is None:report['status']='integer_candidate_audit_pending_NOT_infeasibility';break
                if bad:
                    step['new_cuts']=add(bad);save()
                    if not step['new_cuts']:raise ValueError('exact counterexample was not new to the MIP')
                    continue
                if not set(case['selected'])<=set(audit['all_zero_words']):raise ValueError('integer candidate lost a required zero')
                leaf,physical=export_audited_core(case,candidate,audit)
                report.update(status='verified_integer_counted_coefficient_improvement_REQUIRES_independent_replay',
                    best_core_coefficients=candidate,integer_audit=audit,shared_leaf=leaf,disjoint_leaf=physical,
                    moving_score=assembled_score(candidate,shift),actual_maxQ=physical['max_abs_coefficient'])
                save();break
            else:report['status']='finite_iteration_limit_NOT_infeasibility'
    save();print(dict(status=report['status'],scale=scale,radius=radius,cap=cap,actual=report.get('actual_maxQ'),seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('reference','relaxation','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=100);p.add_argument('--scale',type=float,default=2.);p.add_argument('--radius',type=int,default=2);p.add_argument('--cap',type=int,default=26)
    p.add_argument('--dual-bound',type=Path);p.add_argument('--full-box',action='store_true')
    a=p.parse_args();run(a.reference,a.relaxation,a.output,seconds=a.seconds,scale=a.scale,radius=a.radius,cap=a.cap,dual_bound=a.dual_bound,full_box=a.full_box)

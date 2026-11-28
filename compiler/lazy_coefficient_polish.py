"""After integer feasibility, seek small-coefficient points on that zero face.

Never discover feasibility by capping coefficients: the caller supplies a
verified integer incumbent. LP norm scouting precedes bounded integer
searches. Every improved candidate must satisfy the WHOLE native cube and
independent scalar arithmetic; timeouts retain the valid incumbent.
"""
import copy
import math
import time
import numpy as np
from compiler.lazy_fixed_chart_lp import violations
from scripts.probe_small_NAE_merge_charts import medium_cube,integer_candidate
from scripts.audit_partial_alias_candidate import gray_audit
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,shared_leaf_rank,metrics


def integer_caps_after_feasibility(seed_max,initial,coefficient_target=None):
    if type(seed_max)is not int or seed_max<0 or type(initial)is not int or initial<1:
        raise ValueError('nonnegative verified-incumbent and positive scouting heights required')
    if coefficient_target is not None and(type(coefficient_target)is not int or coefficient_target<1):
        raise ValueError('positive optional post-feasibility coefficient target required')
    ceiling=seed_max if coefficient_target is None else min(seed_max,coefficient_target)
    return sorted({min(ceiling,initial*(2**j))for j in range(3)})


def polish(seed,environment,*,seconds=25,coefficient_target=None):
    import gurobipy as gp
    if not 1<=seed['variables']<=17 or not 4<=seconds<=60:raise ValueError('bounded small verified-incumbent polish required')
    seed=copy.deepcopy(seed);seed['verification']=verify_shared_leaf(seed)
    scalar=gray_audit(seed)
    if scalar['all_zero_words']!=seed['verification']['all_zero_words']:raise ValueError('seed independent cubes disagree')
    _,F,X,valid=medium_cube(seed);bounds=(~valid).astype(np.int8)
    care=seed.get('separator_required_zero_words_before_final_complement',seed['verification']['all_zero_words'])
    if np.any(F[care]@np.asarray(seed['coefficients'],dtype=np.int64)):raise ValueError('seed must preserve designated exact zero face')
    best=seed;started=time.monotonic();deadline=started+seconds;n=seed['variables'];d=F.shape[1]
    active={*care,0,(1 << n)-1,*map(int,np.linspace(0,len(F)-1,384,dtype=np.int64))}
    report=dict(status='verified_incumbent_retained',candidate=best,source_metrics=metrics(seed),LP=[],integer=[],
        coefficient_cap_before_feasibility=False,global_coefficient_optimality_proved=False,
        coefficient_target_after_verified_integer_feasibility=coefficient_target)
    integer_caps_after_feasibility(metrics(seed)['maxQ'],8,coefficient_target)
    with gp.Model('verified_face_low_coefficient_polish',env=environment) as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.75
        model.Params.Method=1;model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
        q=model.addMVar(d,lb=-gp.GRB.INFINITY);T=model.addVar(lb=0,ub=metrics(seed)['maxQ'])
        model.addConstr(q<=T);model.addConstr(q>=-T)
        model.addMConstr(F[care].astype(float),q,'=',np.zeros(len(care)))
        def add(words):
            words=sorted(words);model.addMConstr(F[words].astype(float),q,'>',bounds[words].astype(float))
        add(active);model.setObjective(T);real=None;scouted=1
        lp_deadline=min(deadline,time.monotonic()+4)
        for _ in range(32):
            if lp_deadline-time.monotonic()<.1:break
            model.Params.TimeLimit=min(1,lp_deadline-time.monotonic());model.optimize()
            row=dict(status=int(model.Status),LP_rows=len(active),seconds=float(model.Runtime));report['LP'].append(row)
            if not model.SolCount:break
            real=q.X.copy();scouted=max(1,float(T.X));row['numeric_norm']=scouted
            bad,margin=violations(F,real,bounds);row['full_cube_minimum_margin']=margin
            if not bad:row['full_numeric_cube_feasible']=True;break
            fresh=set(bad)-active
            if not fresh or len(active)+len(fresh)>8192:break
            active.update(fresh);add(fresh)
        initial=1 << max(3,(math.ceil(max(1,2*scouted))-1).bit_length())
        if real is not None:
            from compiler.exact_quadratic_vertex_recovery import recover as recover_vertex
            anchor=int(np.argmax(np.abs(real)));Treal=abs(float(real[anchor]));ties=[]
            if Treal>1e-8:
                for i,value in enumerate(real):
                    if i==anchor or abs(abs(float(value))-Treal)>1e-6:continue
                    row=[0]*d;row[i]=1;row[anchor]=-1 if value*real[anchor]>=0 else 1
                    ties.append((row,0))
            recovery=recover_vertex(F,bounds,care,real,active_words=active,extra_equations=ties)
            report['exact_minimax_vertex_recovery']=recovery
            if recovery['coefficients'] is not None:
                candidate=integer_candidate(seed,recovery['coefficients']);independent=gray_audit(candidate)
                if independent['all_zero_words']!=candidate['verification']['all_zero_words']:
                    raise ValueError('minimax exact-vertex integer cube audits disagree')
                candidate.update(independent_scalar_audit=independent,
                    separator_required_zero_words_before_final_complement=list(care),source_polynomial_restriction_claimed=False)
                if candidate.pop('exact_active_equation_vertex_recovery',False):candidate['source_exact_vertex_before_coefficient_polish']=True
                if shared_leaf_rank(candidate)<shared_leaf_rank(best):best=candidate;report.update(status='integer_verified_minimax_vertex_gain',candidate=best)
        caps=integer_caps_after_feasibility(metrics(seed)['maxQ'],initial,coefficient_target)
        if (coefficient_target is not None and report['LP']
                and report['LP'][-1].get('full_numeric_cube_feasible')
                and report['LP'][-1]['status']==2 and scouted>coefficient_target+1e-7):
            # Allocation heuristic ONLY. This is not a portable lower-bound
            # certificate and never excludes another zero section.
            caps=[];report['integer_target_skipped_by_numeric_LP_scout_NOT_proof']=True
        q.VType=gp.GRB.INTEGER;T.VType=gp.GRB.INTEGER;model.Params.MIPFocus=1;model.Params.Heuristics=.5
        model.Params.SolutionLimit=1
        for cap in caps:
            if deadline-time.monotonic()<.2:break
            T.UB=cap
            if real is not None:q.Start=np.rint(real);T.Start=cap
            for _ in range(8):
                if deadline-time.monotonic()<.2:break
                model.Params.TimeLimit=min(6,deadline-time.monotonic());model.optimize()
                row=dict(cap=cap,status=int(model.Status),seconds=float(model.Runtime),LP_rows=len(active),candidate_verified=False)
                report['integer'].append(row)
                if not model.SolCount:break
                values=tuple(map(int,np.rint(q.X)));bad,margin=violations(F,values,bounds)
                if bad:
                    fresh=set(bad)-active
                    if not fresh or len(active)+len(fresh)>8192:break
                    active.update(fresh);add(fresh);continue
                candidate=integer_candidate(seed,values);independent=gray_audit(candidate)
                if independent['all_zero_words']!=candidate['verification']['all_zero_words']:
                    raise ValueError('polished candidate scalar/vector native cubes disagree')
                candidate.update(independent_scalar_audit=independent,
                    separator_required_zero_words_before_final_complement=list(care),source_polynomial_restriction_claimed=False)
                if candidate.pop('exact_active_equation_vertex_recovery',False):
                    candidate['source_exact_vertex_before_coefficient_polish']=True
                row['candidate_verified']=True;row['metrics']=metrics(candidate)
                if shared_leaf_rank(candidate)<shared_leaf_rank(best):best=candidate;report.update(status='integer_verified_low_coefficient_gain',candidate=best)
                break
            if metrics(best)['maxQ']<=cap:break
    report.update(seconds=time.monotonic()-started,new_metrics=metrics(best),strict_improvement=shared_leaf_rank(best)<shared_leaf_rank(seed))
    return report

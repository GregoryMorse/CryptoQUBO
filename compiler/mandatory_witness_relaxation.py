"""Universal energy cone with ONLY uniquely encoded unit witnesses fixed zero.

An exact contradiction here excludes ANY transversal for this decoder.
A feasible relaxation is NOT a leaf: ambiguous groups still need zeros.
The original full-section APIs and their coverage guards are unchanged.
"""
import time
import numpy as np
from compiler.inverse_witness_groups import census
from compiler.lazy_fixed_chart_lp import violations
from scripts.audit_real_coordinate_conflicts import replay


def forced_words(groups):
    flat=[int(w)for group in groups for w in group]
    if not groups or any(not group for group in groups)or len(flat)!=len(set(flat)):
        raise ValueError('disjoint nonempty literal witness groups required')
    return sorted(group[0]for group in groups if len(group)==1)


def bind_exclusion(chart,proof,group_census):
    fresh=census(chart)
    if fresh['exact_partition_key']!=group_census['exact_partition_key']or fresh['groups']!=group_census['groups']:
        raise ValueError('mandatory groups must replay over the complete original native cube')
    forced=forced_words(group_census['groups'])
    if not set(proof['zero_rows'])<=set(forced):
        raise ValueError('a selected optional zero cannot prove ANY infeasibility')
    checked=replay(dict(chart=chart,care_words=forced,exact_farkas=proof))
    return dict(status='ANY_decoder_excluded_by_mandatory_zero_conflict',
        exact_partition_key=group_census['exact_partition_key'],forced_zero_words=forced,
        independent_scalar_conflict=checked,
        scope='THISfixeddecoderALLtransversals;nototherradicesorallencodings')


def solve_chart(chart,environment,*,seconds=4,seed_proof=None):
    import gurobipy as gp
    from scripts.probe_small_NAE_merge_charts import medium_cube
    from scripts.search_dyadic_sat_lp_any import recover_farkas_conflict
    from compiler.medium_farkas_recovery import recover as recover_medium
    if not .2<=seconds<=20:raise ValueError('bounded explicit mandatory-witness oracle required')
    groups=census(chart);required=forced_words(groups['groups'])
    report=dict(status='mandatory_zero_relaxation_unresolved_NOT_exclusion',candidate=None,
        group_census={k:v for k,v in groups.items()if k!='groups'},care_words=required,iterations=[],
        exact_farkas=None,coefficient_cap_before_feasibility=False)
    if seed_proof is not None and set(seed_proof['zero_rows'])<=set(required):
        report.update(status='ANY_decoder_excluded_by_mandatory_zero_conflict',exact_farkas=seed_proof,
            independent_ANY_exclusion=bind_exclusion(chart,seed_proof,groups),seconds=0)
        return report
    if not required:
        report.update(status='no_mandatory_zeros_relaxation_constant_one_feasible_NOT_leaf',seconds=0)
        return report
    _,F,_,valid=medium_cube(chart);bounds=(~valid).astype(np.int8)
    started=time.monotonic();deadline=started+seconds
    active={0,(1<<chart['variables'])-1,*required,*map(int,np.linspace(0,len(F)-1,256,dtype=np.int64))}
    if seed_proof is not None:active.update(seed_proof['gap_rows'])
    parts=[]
    with gp.Model('mandatory_witness_unbounded_energy_cone',env=environment)as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.75
        model.Params.Method=1;model.Params.FeasibilityTol=1e-9;model.Params.DualReductions=0;model.Params.InfUnbdInfo=1
        q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY)
        def add(words):
            words=sorted(words);parts.append((words,model.addMConstr(F[words].astype(float),q,'>',bounds[words].astype(float))))
        add(active);zeros=model.addMConstr(F[required].astype(float),q,'=',np.zeros(len(required)));model.setObjective(0)
        for _ in range(64):
            remaining=deadline-time.monotonic()
            if remaining<.1:break
            model.Params.TimeLimit=min(2,remaining);model.optimize()
            row=dict(status=int(model.Status),LP_rows=len(active),seconds=float(model.Runtime));report['iterations'].append(row)
            if model.SolCount:
                bad,margin=violations(F,q.X,bounds);row['full_cube_margin']=margin
                if not bad:
                    energy=F@q.X;covered=sum(float(np.min(energy[g]))<=1e-7 for g in groups['groups'])
                    report.update(status='mandatory_zero_relaxation_full_cube_feasible_NOT_leaf',numeric_covered_unit_groups=covered)
                    break
                fresh=set(bad)-active
                if not fresh or len(active)+len(fresh)>8192:break
                active.update(fresh);add(fresh)
            elif model.Status==gp.GRB.INFEASIBLE:
                dual=np.zeros(len(F),dtype=float)
                for words,p in parts:dual[words]=p.FarkasDual
                proof=recover_farkas_conflict(F,bounds,F,required,dual,zeros.FarkasDual,
                    kernel_support_limit=128,kernel_feature_limit=160)
                if proof is None and F.shape[1]>128:proof=recover_medium(F,bounds,required,dual,zeros.FarkasDual)
                if proof is not None:
                    report.update(status='ANY_decoder_excluded_by_mandatory_zero_conflict',exact_farkas=proof,
                        independent_ANY_exclusion=bind_exclusion(chart,proof,groups))
                break
            else:break
    report.update(seconds=time.monotonic()-started,final_LP_rows=len(active))
    return report

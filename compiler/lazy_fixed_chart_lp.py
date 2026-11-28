"""Unbounded fixed-section LP with full-cube streamed separation.

Only violated rows enter the LP. A full original-cube scan and integer
recovery still gate every positive. An infeasible partial LP can exclude
the fixed section ONLY with an exactly checked Farkas identity whose row
indices refer to the original cube. No statement about ANY sections follows.
"""
import time
import numpy as np


def violations(F,q,bounds,*,batch=384):
    q=np.asarray(q,dtype=float);bounds=np.asarray(bounds)
    if (F.ndim!=2 or F.dtype.kind not in 'biu' or q.shape!=(F.shape[1],) or bounds.shape!=(len(F),)
            or not np.all(np.isfinite(q)) or np.max(np.abs(q),initial=0)>1e12
            or not 1<=batch<=1024 or F.nbytes>32*(1 << 20)):
        raise ValueError('bounded streamed feature/energy separation required')
    bad=[];margins=[];minimum=float('inf')
    for start in range(0,len(F),4096):
        gap=F[start:start+4096]@q-bounds[start:start+4096]
        minimum=min(minimum,float(gap.min(initial=float('inf'))))
        local=np.flatnonzero(gap < -1e-7)
        bad.extend(map(int,local+start));margins.extend(map(float,gap[local]))
    if len(bad)>batch:
        indices=np.argpartition(np.asarray(margins),batch-1)[:batch]
        bad=[bad[i] for i in indices]
    return sorted(bad),minimum


def solve_chart(chart,environment,*,seconds=25,care=None,exact_vertex=False,active_row_limit=8192):
    import gurobipy as gp
    from scripts.probe_small_NAE_merge_charts import medium_cube,integer_candidate,chart_for_new_separator
    from scripts.polish_streaming_fixed_leaf import common_denominator_candidates
    from scripts.audit_partial_alias_candidate import gray_audit
    from scripts.search_dyadic_sat_lp_any import recover_farkas_conflict
    chart=chart_for_new_separator(chart)
    if (not 1<=chart['variables']<=17 or not .2<=seconds<=60
            or active_row_limit not in (8192,16384) or type(active_row_limit)is not int):
        raise ValueError('explicit <=17-coordinate lazy LP profile and bounded row budget required')
    _bits,F,X,valid=medium_cube(chart);bounds=(~valid).astype(np.int8)
    if care is None:
        preferred={}
        for w in chart['mapped_source_zero_words']:
            a=int(X[w])
            if a not in preferred or (int(w).bit_count(),w)<(int(preferred[a]).bit_count(),preferred[a]):preferred[a]=w
        care=sorted(preferred.values())
    if (not care or len(set(care))!=len(care) or any(type(w) is not int or not 0<=w<len(F) or not valid[w] for w in care)
            or set(map(int,X[care]))!=set(map(int,X[valid]))):
        raise ValueError('fixed zeros must be valid and cover every unit group')
    started=time.monotonic();deadline=started+seconds;n=chart['variables']
    seeds={0,(1 << n)-1,*care,*[1 << i for i in range(n)],
        *[(1 << i)|(1 << j) for i in range(n) for j in range(i+1,n)],
        *map(int,np.linspace(0,len(F)-1,min(256,len(F)),dtype=np.int64))}
    active=set(seeds)
    report=dict(status='lazy_fixed_section_unresolved_NOT_ANY_exclusion',candidate=None,iterations=[],
        chart=chart,care_words=care,exact_farkas=None,coefficient_cap_before_feasibility=False,
        source_native_cube_rows=len(F),initial_LP_rows=len(active),maximum_active_LP_rows=active_row_limit,
        scope='THISfixedone-per-unitsection,notANYalternatewitnessesorotherdecoders.')
    with gp.Model('lazy_fixed_zero_section_unbounded_LP',env=environment) as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.75
        model.Params.Method=1;model.Params.FeasibilityTol=1e-9;model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
        q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY)
        parts=[]
        def add(words):
            words=sorted(words)
            part=model.addMConstr(F[words].astype(float),q,'>',bounds[words].astype(float))
            parts.append((words,part))
        add(active)
        zeros=model.addMConstr(F[care].astype(float),q,'=',np.zeros(len(care)));model.setObjective(0)
        for iteration in range(128):
            remaining=deadline-time.monotonic()
            if remaining<.1:break
            model.Params.TimeLimit=min(4,remaining);model.optimize()
            row=dict(iteration=iteration,LP_rows=len(active),LP_status=int(model.Status),LP_seconds=float(model.Runtime))
            report['iterations'].append(row)
            if model.SolCount:
                bad,minimum=violations(F,q.X,bounds);row.update(violating_rows_returned=len(bad),minimum_numeric_margin=minimum)
                if not bad:
                    for point in common_denominator_candidates(q.X,F[care],maximum=10**7,denominator_limit=1024):
                        try:candidate=integer_candidate(chart,point)
                        except ValueError:continue
                        independent=gray_audit(candidate)
                        if independent['all_zero_words']!=candidate['verification']['all_zero_words']:
                            raise ValueError('lazy LP scalar/vector integer cube audits disagree')
                        if not set(care)<=set(candidate['verification']['all_zero_words']):continue
                        candidate.update(independent_scalar_audit=independent,
                            separator_required_zero_words_before_final_complement=list(care),
                            source_polynomial_restriction_claimed=False,lazy_LP_full_original_cube_replayed=True)
                        report.update(status='integer_verified_lazy_fixed_section_separator',candidate=candidate)
                        break
                    if report['candidate'] is None:
                        report['real_feasible_vector']=list(map(float,q.X))
                        report['real_feasible_active_words']=sorted(active)
                        if exact_vertex:
                            from compiler.exact_quadratic_vertex_recovery import recover as recover_vertex
                            recovery=recover_vertex(F,bounds,care,q.X,active_words=active)
                            report['exact_vertex_recovery']=recovery
                            if recovery['coefficients'] is not None:
                                candidate=integer_candidate(chart,recovery['coefficients']);independent=gray_audit(candidate)
                                if independent['all_zero_words']!=candidate['verification']['all_zero_words']:
                                    raise ValueError('exact-vertex scalar/vector cube audits disagree')
                                if not set(care)<=set(candidate['verification']['all_zero_words']):
                                    raise ValueError('exact recovered vertex lost required unit zeros')
                                candidate.update(independent_scalar_audit=independent,
                                    separator_required_zero_words_before_final_complement=list(care),
                                    source_polynomial_restriction_claimed=False,exact_active_equation_vertex_recovery=True)
                                report.update(status='integer_verified_lazy_exact_vertex_separator',candidate=candidate)
                        if report['candidate'] is None:report['status']='lazy_full_cube_numeric_feasible_integer_recovery_unresolved'
                    break
                fresh=set(bad)-active
                if not fresh:report['status']='lazy_numeric_active_row_disagreement_NOT_exclusion';break
                if len(active)+len(fresh)>active_row_limit:report['status']='lazy_active_row_size_guard_NOT_exclusion';break
                active.update(fresh);add(fresh)
            elif model.Status==gp.GRB.INFEASIBLE:
                dual=np.zeros(len(F),dtype=float)
                for words,part in parts:dual[words]=part.FarkasDual
                proof=recover_farkas_conflict(F,bounds,F,care,dual,zeros.FarkasDual,
                    kernel_support_limit=128,kernel_feature_limit=160)
                if proof is None and F.shape[1]>128:
                    from compiler.medium_farkas_recovery import recover as recover_medium
                    proof=recover_medium(F,bounds,care,dual,zeros.FarkasDual)
                report['exact_farkas']=proof
                report['status']='THIS_fixed_section_exactly_infeasible_by_lazy_LP' if proof is not None else 'lazy_numeric_infeasible_ray_unrecovered_NOT_exclusion'
                break
            else:report['status']='lazy_LP_time_or_resource_limit_NOT_exclusion';break
    report.update(seconds=time.monotonic()-started,final_LP_rows=len(active))
    return report

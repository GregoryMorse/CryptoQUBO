"""Exact-cut SAT/LP decomposition for fixed small affine decoder charts.

The coefficient LP is UNBOUNDED. No coefficient cap, arbitrary big-M,
Sidon condition, inherited zero section, or numerical-only conflict is
allowed. Only checked integer Farkas rays become SAT clauses. Positive
polynomials still need rational-to-integer recovery and full cube audits.
"""
import time
from threading import Timer
import numpy as np
from scripts.search_dyadic_sat_lp_any import (selection_cnf,recover_farkas_conflict,
    verify_farkas_conflict,verify_rup_proof)
from scripts.certify_affine_root_enumeration import explicit_empty_step


def conflict_clause(matrix,bounds,proof,variables):
    verify_farkas_conflict(matrix,bounds,matrix,proof,maximum_bigint_features=128)
    if any(row not in variables for row in proof['zero_rows']):
        raise ValueError('exact conflict must use only selectable semantic zero rows')
    return sorted(-variables[row] for row in proof['zero_rows'])


def solve_rows(F,bounds,groups,environment,*,seconds=60,lp_seconds=6,preferred=(),recover=None):
    from pysat.solvers import Solver
    import gurobipy as gp
    F=np.asarray(F);bounds=np.asarray(bounds)
    if (F.dtype.kind not in 'biu' or F.ndim!=2 or not 1<=len(F)<=65536 or not 1<=F.shape[1]<=128
            or F.nbytes>32*(1 << 20) or np.any((F!=0)&(F!=1)) or bounds.shape!=(len(F),)
            or np.any((bounds!=0)&(bounds!=1)) or not 1<=len(groups)<=128
            or not 1<=seconds<=120 or not .2<=lp_seconds<=8):
        raise ValueError('bounded small Boolean feature cone and finite LP budget required')
    flat=[int(i) for group in groups for i in group]
    if (not flat or len(flat)>4096 or len(flat)!=len(set(flat)) or any(not group for group in groups)
            or any(not 0<=i<len(F) or bounds[i] for i in flat)):
        raise ValueError('disjoint, nonempty arithmetic-valid witness groups required')
    variables,clauses=selection_cnf(groups)
    if any(w not in variables for w in preferred):raise ValueError('preferred zeros must be arithmetic-valid, not forced anchors')
    report=dict(status='ANY_Benders_budget_NOT_exclusion',candidate=None,iterations=[],learned_conflicts=[],
        group_sizes=list(map(len,groups)),master_variables=len(variables),base_CNF_clauses=len(clauses),
        coefficient_cap_before_feasibility=False,big_M_used=False,numerical_negative_is_NOT_a_cut=True,
        original_zero_words_are_preferences_NOT_constraints=True)
    started=time.monotonic();deadline=started+seconds
    with Solver(name='g4',bootstrap_with=clauses,with_proof=True) as master:
        if preferred:
            preferred=set(preferred);master.set_phases([var if row in preferred else -var for row,var in variables.items()])
        with gp.Model('fixed_chart_ANY_unbounded_LP_oracle',env=environment) as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.75
            model.Params.Method=1;model.Params.FeasibilityTol=1e-9
            model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
            q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY)
            gap=model.addMConstr(F.astype(float),q,'>',bounds.astype(float));model.setObjective(0)
            for iteration in range(128):
                remaining=deadline-time.monotonic()
                if remaining<.1:break
                timer=Timer(min(2,remaining),master.interrupt);timer.start()
                try:answer=master.solve_limited(expect_interrupt=True)
                finally:timer.cancel();master.clear_interrupt()
                if answer is None:report['status']='ANY_master_timeout_NOT_exclusion';break
                if answer is False:
                    lines=explicit_empty_step(master.get_proof())
                    if len(lines)>12000:report['status']='ANY_master_RUP_size_guard_NOT_exclusion';break
                    checked=verify_rup_proof([*clauses,*[r['clause'] for r in report['learned_conflicts']]],lines)
                    report.update(status='THIS_fixed_chart_ANY_exactly_infeasible',independent_master_RUP=checked,proof_lines=lines)
                    break
                assignment=set(v for v in master.get_model() if v>0)
                selected=sorted(row for row,var in variables.items() if var in assignment)
                if len(selected)!=len(groups) or any(sum(variables[int(i)] in assignment for i in group)!=1 for group in groups):
                    raise ValueError('SAT master lost one-witness-per-unit semantics')
                zeros=model.addMConstr(F[selected].astype(float),q,'=',np.zeros(len(selected)))
                model.Params.TimeLimit=min(lp_seconds,max(.05,deadline-time.monotonic()));model.optimize()
                row=dict(selected_zero_words=selected,LP_status=int(model.Status),LP_seconds=float(model.Runtime),exact_conflict=None)
                report['iterations'].append(row)
                if model.SolCount:
                    candidate=recover(q.X,selected) if recover is not None else None
                    if candidate is not None:
                        report.update(status='integer_verified_ANY_Benders_separator',candidate=candidate)
                    else:report['status']='real_ANY_separator_found_integer_recovery_unresolved'
                    break
                if model.Status==gp.GRB.INFEASIBLE:
                    proof=recover_farkas_conflict(F,bounds,F,selected,gap.FarkasDual,zeros.FarkasDual,
                        kernel_support_limit=128,kernel_feature_limit=128)
                    if proof is None:report['status']='unrecovered_LP_ray_NO_cut_NOT_exclusion';break
                    clause=conflict_clause(F,bounds,proof,variables)
                    row['exact_conflict']=dict(zero_support=len(proof['zero_rows']),
                        strict_integer_contradiction=proof['strict_integer_contradiction'])
                    report['learned_conflicts'].append(dict(proof=proof,clause=clause))
                    master.add_clause(clause)
                else:
                    report['status']='LP_unresolved_NO_cut_NOT_exclusion';break
                model.remove(zeros);model.update()
    report['seconds']=time.monotonic()-started
    report['iterations_completed']=len(report['iterations'])
    return report


def solve_chart(chart,environment,*,seconds=90):
    from scripts.probe_small_NAE_merge_charts import cube,integer_candidate,chart_for_new_separator
    from scripts.polish_streaming_fixed_leaf import common_denominator_candidates
    from scripts.audit_partial_alias_candidate import gray_audit
    chart=chart_for_new_separator(chart)
    if not 1<=chart['variables']<=15:raise ValueError('explicit <=15-coordinate ANY Benders chart required')
    bits,F,X,valid=cube(chart);rows=np.flatnonzero(valid)
    groups=[list(map(int,rows[X[rows]==a])) for a in sorted(set(map(int,X[rows])))]
    import math
    if set(map(int,X[rows]))!={a for a in range(chart['modulus']) if math.gcd(a,chart['modulus'])==1}:
        raise ValueError('decoder chart misses unit groups before synthesis')
    def recover(q,selected):
        for point in common_denominator_candidates(q,F[selected],maximum=10**7,denominator_limit=1024):
            try:candidate=integer_candidate(chart,point)
            except ValueError:continue
            independent=gray_audit(candidate)
            if independent['all_zero_words']!=candidate['verification']['all_zero_words']:
                raise ValueError('independent native-cube ANY oracles disagree')
            if not set(selected)<=set(candidate['verification']['all_zero_words']):continue
            candidate.update(independent_scalar_audit=independent,ANY_unit_section_chosen_by_exact_conflict_Benders=True,
                separator_required_zero_words_before_final_complement=selected,
                ancestral_source_zero_words_NOT_required=list(chart.get('mapped_source_zero_words',[])),
                source_polynomial_restriction_claimed=False)
            return candidate
        return None
    return solve_rows(F,(~valid).astype(np.int8),groups,environment,seconds=seconds,
        preferred=chart.get('mapped_source_zero_words',()),recover=recover)

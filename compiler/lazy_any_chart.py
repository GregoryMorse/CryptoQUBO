"""Exact-cut ANY master with freshly streamed fixed-section subproblems.

Explicit17-coordinate/154-feature profile. Legacy small ANY APIs keep their
limits. Every seed/new cut is an independently checked integer Farkas ray;
all negative master decisions need an independent RUP proof. A timed-out
subproblem never licenses excluding its chosen unit representatives.
"""
from threading import Timer
import time
import numpy as np
from compiler.lazy_fixed_chart_lp import solve_chart as fixed_section
from scripts.search_dyadic_sat_lp_any import selection_cnf,verify_farkas_conflict,verify_rup_proof
from scripts.certify_affine_root_enumeration import explicit_empty_step


def conflict_clause(F,bounds,proof,variables):
    if F.shape[1]>160 or len(F)>131072 or F.nbytes>32*(1 << 20):
        raise ValueError('explicit medium lazy ANY feature profile required')
    verify_farkas_conflict(F,bounds,F,proof,maximum_bigint_features=160)
    if any(w not in variables for w in proof['zero_rows']):raise ValueError('only valid selectable zero rows may appear in a cut')
    return sorted(-variables[w] for w in proof['zero_rows'])


def solve_chart(chart,environment,*,seconds=30,seed_proofs=(),exact_vertex=False,
                active_row_limit=8192,max_iterations=64):
    from pysat.solvers import Solver
    from scripts.probe_small_NAE_merge_charts import medium_cube,chart_for_new_separator
    chart=chart_for_new_separator(chart)
    if (not 1<=chart['variables']<=17 or not 1<=seconds<=90 or type(exact_vertex)is not bool
            or type(active_row_limit)is not int or active_row_limit not in (8192,16384)
            or type(max_iterations)is not int or not 1<=max_iterations<=1024):
        raise ValueError('bounded explicit17-port ANY profile required')
    _,F,X,valid=medium_cube(chart);bounds=(~valid).astype(np.int8);rows=np.flatnonzero(valid)
    groups=[list(map(int,rows[X[rows]==a])) for a in sorted(set(map(int,X[rows])))]
    if not 1<=sum(map(len,groups))<=4096:raise ValueError('bounded valid-witness master required')
    variables,base=selection_cnf(groups);cuts=[]
    for proof in seed_proofs:
        clause=conflict_clause(F,bounds,proof,variables);cuts.append(dict(proof=proof,clause=clause,source='checked_seed'))
    report=dict(status='lazy_ANY_budget_NOT_exclusion',candidate=None,iterations=[],learned_conflicts=cuts,
        unit_groups=len(groups),selector_variables=len(variables),coefficient_cap_before_feasibility=False,
        fixed_section_numeric_negatives_NEVER_used_as_cuts=True,
        maximum_active_LP_rows=active_row_limit,maximum_master_iterations=max_iterations)
    preferred=set(chart.get('mapped_source_zero_words',()));started=time.monotonic();deadline=started+seconds
    with Solver(name='g4',bootstrap_with=[*base,*[r['clause'] for r in cuts]],with_proof=True) as master:
        master.set_phases([v if w in preferred else -v for w,v in variables.items()])
        for iteration in range(max_iterations):
            remaining=deadline-time.monotonic()
            if remaining<.2:break
            timer=Timer(min(2,remaining),master.interrupt);timer.start()
            try:answer=master.solve_limited(expect_interrupt=True)
            finally:timer.cancel();master.clear_interrupt()
            if answer is None:report['status']='lazy_ANY_master_timeout_NOT_exclusion';break
            if answer is False:
                lines=explicit_empty_step(master.get_proof())
                if len(lines)>12000:report['status']='lazy_ANY_RUP_size_guard_NOT_exclusion';break
                checked=verify_rup_proof([*base,*[r['clause'] for r in cuts]],lines)
                report.update(status='THIS_fixed_decoder_chart_ANY_exactly_infeasible',independent_master_RUP=checked,proof_lines=lines)
                break
            assignment={v for v in master.get_model() if v>0}
            selected=sorted(w for w,v in variables.items() if v in assignment)
            if len(selected)!=len(groups) or any(sum(variables[w] in assignment for w in g)!=1 for g in groups):
                raise ValueError('lazy master failed one-zero-witness-per-unit semantics')
            result=fixed_section(chart,environment,seconds=min(6,max(.2,deadline-time.monotonic())),
                                 care=selected,exact_vertex=exact_vertex,active_row_limit=active_row_limit)
            report['iterations'].append(dict(status=result['status'],seconds=result['seconds'],
                LP_rows=result['final_LP_rows'],LP_iterations=len(result['iterations']),selected_zero_words=selected))
            if result['candidate'] is not None:
                report.update(status='integer_verified_lazy_ANY_separator',candidate=result['candidate']);break
            if result['exact_farkas'] is None:
                report['status']='lazy_ANY_subproblem_unresolved_NO_cut_NOT_exclusion';break
            proof=result['exact_farkas'];clause=conflict_clause(F,bounds,proof,variables)
            cuts.append(dict(proof=proof,clause=clause,source='exact_streamed_LP'))
            master.add_clause(clause)
    report.update(seconds=time.monotonic()-started,iterations_completed=len(report['iterations']))
    return report

"""Coefficient-aware descent across zero sections, not a feasibility oracle.

Alternate LPs minimizing T+lambda*sum(selected valid energies) with choosing
the minimum-energy witness of each unit. Only universal energy inequalities
and coefficient-norm epigraph constraints are imposed. No chosen witness
is silently fixed. Failures never prove infeasibility. Entire-cube integer
verification gates every positive; coefficient caps are not used.
"""
import time
import random
import numpy as np
from compiler.inverse_witness_groups import census
from compiler.lazy_fixed_chart_lp import violations
from sat_qubo.shared_inverse_leaf import metrics,shared_leaf_rank


def missing_objective_rows(selected,active):
    """The lazy LP must contain E(w)>=0 for EVERY objective witness.

    Otherwise a new preference after a restart can make the partial LP
    artificially unbounded before separation has a primal point to inspect.
    """
    if any(type(w)is not int or w<0 for w in selected):raise ValueError('literal objective witness words required')
    return sorted(set(selected)-set(active))


def search(chart,environment,*,seconds=40,incumbent=None,seed=2456):
    import gurobipy as gp
    from scripts.probe_small_NAE_merge_charts import medium_cube,integer_candidate
    from scripts.polish_streaming_fixed_leaf import common_denominator_candidates
    from compiler.exact_quadratic_vertex_recovery import recover as recover_vertex
    from scripts.audit_partial_alias_candidate import gray_audit
    if not 5<=seconds<=90:raise ValueError('bounded coefficient-aware witness descent required')
    groups=census(chart);_,F,_,valid=medium_cube(chart);bounds=(~valid).astype(np.int8)
    rows=groups['groups'];rng=random.Random(seed);preferred=set(chart.get('mapped_source_zero_words',()))
    selected=[min(g,key=lambda w:(w not in preferred,w.bit_count(),w))for g in rows]
    best=incumbent
    if incumbent is not None:
        best=integer_candidate(chart,tuple(incumbent['coefficients']));gray_audit(best)
    report=dict(status='soft_witness_descent_unresolved_NOT_exclusion',candidate=best,iterations=[],
        source_incumbent_metrics=metrics(best)if best is not None else None,
        unit_groups=len(rows),valid_witnesses=groups['valid_native_words'],best_covered_unit_groups=0,
        coefficient_cap_used=False,selected_witnesses_ARE_NOT_forced_zero=True,exclusion_clauses_learned=0,
        every_objective_witness_nonnegative_row_present=True)
    started=time.monotonic();deadline=started+seconds
    active={0,(1<<chart['variables'])-1,*selected,*map(int,np.linspace(0,len(F)-1,256,dtype=np.int64))}
    seen={};misses=np.zeros(len(rows),dtype=np.int64)
    with gp.Model('soft_ANY_witness_and_coefficient_descent',env=environment)as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=.75
        model.Params.FeasibilityTol=1e-9
        q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY);T=model.addVar(lb=0)
        model.addConstr(q<=T);model.addConstr(q>=-T)
        def add(words):
            words=sorted(words);model.addMConstr(F[words].astype(float),q,'>',bounds[words].astype(float))
        add(active)
        for iteration in range(48):
            if deadline-time.monotonic()<.2:break
            # Low penalties permit leaving a known high-Q zero face; large
            # penalties subsequently ask whether the new face can close.
            penalty=(.5,2.,8.,32.)[(iteration//4)%4]
            if iteration%16==0 and iteration:
                selected=[rng.choice(g)for g in rows];misses[:]=0
            objective_rows=missing_objective_rows(selected,active)
            if len(active)+len(objective_rows)>8192:
                report['status']='soft_objective_row_size_guard_NOT_exclusion';break
            if objective_rows:active.update(objective_rows);add(objective_rows)
            objective=(1+np.minimum(misses,3))@F[selected].astype(float)
            model.setObjective(T+penalty*(objective@q))
            row=dict(iteration=iteration,penalty=penalty,selected_zero_preferences=list(selected),
                numeric_full_cube_feasible=False,LP_steps=[]);report['iterations'].append(row)
            for _ in range(32):
                remaining=deadline-time.monotonic()
                if remaining<.2:break
                model.Params.TimeLimit=min(2,remaining);model.optimize()
                row['LP_steps'].append(dict(status=int(model.Status),seconds=float(model.Runtime),LP_rows=len(active)))
                if model.Status in(gp.GRB.UNBOUNDED,gp.GRB.INF_OR_UNBD,gp.GRB.INFEASIBLE):
                    raise ValueError('constant-one proves this epigraph/energy/objective LP feasible and bounded')
                if not model.SolCount:break
                bad,margin=violations(F,q.X,bounds)
                if not bad:row.update(numeric_full_cube_feasible=True,full_cube_margin=margin);break
                fresh=set(bad)-active
                if not fresh or len(active)+len(fresh)>8192:break
                active.update(fresh);add(fresh)
            if not row['numeric_full_cube_feasible']:break
            real=q.X.copy();energy=F@real
            minima=np.asarray([float(np.min(energy[g]))for g in rows]);selected=[g[int(np.argmin(energy[g]))]for g in rows]
            covered=int(np.count_nonzero(minima<=1e-7));report['best_covered_unit_groups']=max(report['best_covered_unit_groups'],covered)
            row.update(covered_unit_groups=covered,numeric_norm=float(T.X),sum_group_minimum_energy=float(minima.sum()))
            if covered==len(rows):
                points=list(common_denominator_candidates(real,F[selected],maximum=10**7,denominator_limit=1024))
                if not points:
                    anchor=int(np.argmax(np.abs(real)));radius=abs(float(real[anchor]));ties=[]
                    for i,v in enumerate(real):
                        if i!=anchor and abs(abs(float(v))-radius)<=1e-6:
                            tie=[0]*F.shape[1];tie[i]=1;tie[anchor]=-1 if v*real[anchor]>=0 else 1;ties.append((tie,0))
                    recovered=recover_vertex(F,bounds,list(map(int,selected)),real,active_words=active,extra_equations=ties)
                    row['exact_vertex_recovery']=recovered
                    if recovered['coefficients']is not None:points=[recovered['coefficients']]
                for values in points:
                    try:candidate=integer_candidate(chart,tuple(map(int,values)))
                    except ValueError:continue
                    scalar=gray_audit(candidate)
                    if scalar['all_zero_words']!=candidate['verification']['all_zero_words']:raise ValueError('soft witness integer cube audits disagree')
                    candidate.update(independent_scalar_audit=scalar,separator_required_zero_words_before_final_complement=list(map(int,selected)),
                        source_polynomial_restriction_claimed=False,ANY_witnesses_selected_by_soft_coefficient_descent=True,
                        ancestral_zero_chart_NOT_required=True)
                    if best is None or shared_leaf_rank(candidate)<shared_leaf_rank(best):
                        best=candidate;report.update(status='integer_verified_soft_witness_gain',candidate=best)
                    break
            misses=np.where(minima>1e-7,misses+1,np.maximum(0,misses-1))
            signature=tuple(selected);seen[signature]=seen.get(signature,0)+1
            if seen[signature]>1:
                selected=[g[rng.randrange(min(len(g),4))]for g in rows]
                row['heuristic_restart_NO_exclusion']=True
    report.update(seconds=time.monotonic()-started,
        strict_improvement=best is not None and(incumbent is None or shared_leaf_rank(best)<shared_leaf_rank(incumbent)))
    return report

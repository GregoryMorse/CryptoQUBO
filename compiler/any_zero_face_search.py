"""Unbounded feasible-cone search for zero representatives, not a proof oracle.

Alternate a linear objective on one witness per unit with selecting the
lowest-energy witnesses of the resulting globally nonnegative polynomial.
Every LP stays feasible (constant1 is a seed). Failures never learn cuts or
claim infeasibility. Restarts escape repeated faces. Only independently
integer/cube-verified positives can leave this heuristic.
"""
import random
import time
import numpy as np


def search_rows(F,bounds,groups,environment,*,seconds=60,preferred=(),recover=None):
    import gurobipy as gp
    F=np.asarray(F);bounds=np.asarray(bounds)
    if (F.dtype.kind not in 'biu' or F.ndim!=2 or not 1<=len(F)<=65536 or not 1<=F.shape[1]<=128
            or F.nbytes>32*(1 << 20) or np.any((F!=0)&(F!=1)) or bounds.shape!=(len(F),)
            or np.any((bounds!=0)&(bounds!=1)) or not 1<=len(groups)<=128 or not 1<=seconds<=120):
        raise ValueError('bounded small Boolean energy cone required')
    rows=[int(w) for group in groups for w in group]
    if (len(rows)!=len(set(rows)) or any(not group for group in groups)
            or any(not 0<=w<len(F) or bounds[w] for w in rows)):
        raise ValueError('disjoint nonempty valid witness groups required')
    if any(w not in rows for w in preferred):raise ValueError('preferences must be semantic-valid words')
    rng=random.Random(2414);preferred=set(preferred)
    selected=[min(group,key=lambda w:(w not in preferred,int(w).bit_count(),int(w))) for group in groups]
    groups=[np.asarray(g,dtype=np.int64) for g in groups]
    report=dict(status='heuristic_ANY_zero_face_search_unresolved_NOT_exclusion',candidate=None,iterations=[],
        best_covered_unit_groups=0,unit_groups=len(groups),coefficient_cap_before_feasibility=False,
        learned_exclusion_clauses=0,numerical_or_heuristic_failure_NEVER_claims_infeasibility=True)
    started=time.monotonic();deadline=started+seconds;seen={};misses=np.zeros(len(groups),dtype=np.int64)
    with gp.Model('ANY_nonnegative_zero_face_objectives',env=environment) as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.75
        model.Params.Method=1;model.Params.FeasibilityTol=1e-9
        q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY)
        model.addMConstr(F.astype(float),q,'>',bounds.astype(float))
        for iteration in range(64):
            remaining=deadline-time.monotonic()
            if remaining<.1:break
            weights=1+np.minimum(misses,7)
            objective=np.asarray(weights,dtype=float)@F[selected].astype(float)
            model.setObjective(objective@q);model.Params.TimeLimit=min(6,remaining);model.optimize()
            row=dict(iteration=iteration,LP_status=int(model.Status),LP_seconds=float(model.Runtime),
                objective_witnesses=list(map(int,selected)),covered_unit_groups=None,face_restart=False)
            report['iterations'].append(row)
            if not model.SolCount:
                report['status']='zero_face_LP_unresolved_NOT_exclusion';break
            energies=F@q.X
            if np.any(energies<bounds-1e-6):raise ValueError('numeric zero-face point violates universal energy cone')
            minima=np.asarray([float(energies[g].min()) for g in groups])
            covered=int(np.count_nonzero(minima<=1e-7));row['covered_unit_groups']=covered
            row['sum_group_minimum_energy']=float(minima.sum())
            row['maximum_group_minimum_energy']=float(minima.max())
            report['best_covered_unit_groups']=max(report['best_covered_unit_groups'],covered)
            minima_rows=[int(g[np.argmin(energies[g])]) for g in groups]
            if covered==len(groups):
                candidate=recover(q.X,minima_rows) if recover is not None else None
                if candidate is not None:report.update(status='integer_verified_ANY_zero_face_separator',candidate=candidate)
                else:report['status']='numeric_ALL_units_zero_integer_recovery_unresolved'
                break
            misses=np.where(minima>1e-7,misses+1,np.maximum(0,misses-1))
            signature=tuple(minima_rows);seen[signature]=seen.get(signature,0)+1
            if seen[signature]>1 or iteration%8==7:
                # No nogood is learned: these are deliberately heuristic
                # moves between feasible energy faces, not exclusion proofs.
                selected=[]
                for g in groups:
                    order=g[np.argsort(energies[g],kind='stable')]
                    selected.append(int(order[rng.randrange(min(4,len(order)))]))
                row['face_restart']=True
            else:selected=minima_rows
    report['seconds']=time.monotonic()-started
    return report


def search_chart(chart,environment,*,seconds=90):
    import math
    from scripts.probe_small_NAE_merge_charts import cube,integer_candidate,chart_for_new_separator
    from scripts.polish_streaming_fixed_leaf import common_denominator_candidates
    from scripts.audit_partial_alias_candidate import gray_audit
    chart=chart_for_new_separator(chart)
    if not 1<=chart['variables']<=15:raise ValueError('explicit <=15-coordinate zero-face chart required')
    _bits,F,X,valid=cube(chart);rows=np.flatnonzero(valid)
    units=sorted(set(map(int,X[rows])))
    if set(units)!={a for a in range(chart['modulus']) if math.gcd(a,chart['modulus'])==1}:
        raise ValueError('decoder chart misses inverse units before synthesis')
    groups=[list(map(int,rows[X[rows]==a])) for a in units]
    def recover(q,selected):
        for point in common_denominator_candidates(q,F[selected],maximum=10**7,denominator_limit=1024):
            try:candidate=integer_candidate(chart,point)
            except ValueError:continue
            independent=gray_audit(candidate)
            if independent['all_zero_words']!=candidate['verification']['all_zero_words']:
                raise ValueError('integer zero-face scalar/vector cube audits disagree')
            if not set(selected)<=set(candidate['verification']['all_zero_words']):continue
            candidate.update(independent_scalar_audit=independent,ANY_unit_section_chosen_by_zero_face_search=True,
                separator_required_zero_words_before_final_complement=selected,
                ancestral_source_zero_words_NOT_required=list(chart.get('mapped_source_zero_words',[])),
                source_polynomial_restriction_claimed=False)
            return candidate
        return None
    return search_rows(F,(~valid).astype(np.int8),groups,environment,seconds=seconds,
        preferred=chart.get('mapped_source_zero_words',()),recover=recover)

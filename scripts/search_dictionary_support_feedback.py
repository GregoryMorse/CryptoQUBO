"""Finite arithmetic-master / exact separator-cut coordinate search.

An arithmetic optimum is not a QUBO. Feed a checked fixed-code Farkas
contradiction back to the support master ONLY when an exact Smith/field
calculation proves that this support has a unique pair of residue readouts.
The no-good excludes this EXACT support, never its strict supersets.

This searches one source Boolean dictionary, preserving all source zeros.
It is not an unrestricted ANY search or a uniform-family construction.
Odd-prime semantic quartet cuts are additionally valid across entire
support families without a readout-uniqueness assumption. Their separate
coefficient-independent variable bound applies to arbitrary affine decoders.
"""
from pathlib import Path
import argparse
import copy
import json
import math
import sys
import time

import numpy as np
from sympy import Matrix, ZZ, isprime
from sympy.matrices.normalforms import smith_normal_form

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from compiler.modular_boolean_dictionary import rref_mod_prime
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.polish_streaming_fixed_leaf import features
from scripts.probe_exact_signed_trit_two_state_cell import verify_farkas
from scripts.probe_small_NAE_merge_charts import canonical_chart, chart_key, cube
from scripts.propose_minimum_support_dictionary import source_dictionary
from sat_qubo.shared_inverse_leaf import (
    compile_shared_inverse_leaf, inverse_leaf_fingerprint, metrics, verify_shared_leaf,
)


def unique_readout_certificate(columns, scales, modulus):
    """Injective readout parameters with their exact natural residue orders.

    V_j has order m/scales[j]. Over Z/m the kernel size is
    m**(k-rank) * product(gcd(d_i,m)). The known coordinate-period
    kernel has size product(scales). Equality proves uniqueness within
    the declared fundamental parameter box. Smith arithmetic is exact.
    """
    V = np.asarray(columns)
    s = list(map(int, scales))
    if V.ndim != 2 or V.dtype.kind not in 'biu' or not V.shape[1] or len(s) != V.shape[1]:
        raise ValueError('nonempty exact integer readout columns required')
    if not (isprime(modulus) or (modulus >= 2 and modulus & (modulus - 1) == 0)):
        raise ValueError('prime or dyadic coefficient ring required')
    if any(a <= 0 or modulus % a for a in s):
        raise ValueError('exact natural coordinate scales required')
    actual = [math.gcd(modulus, *map(int, V[:, j])) for j in range(len(s))]
    if actual != s:
        raise ValueError('declared scales are not the exact column periods')
    if isprime(modulus):
        rank = len(rref_mod_prime(V, modulus)[1])
        diagonal = [1] * rank
        kernel = int(modulus) ** (len(s) - rank)
        method = 'exact_prime_field_rank'
    else:
        D = smith_normal_form(Matrix(V.tolist()), domain=ZZ)
        diagonal = [abs(int(D[i, i])) for i in range(min(D.shape)) if D[i, i]]
        kernel = int(modulus) ** (len(s) - len(diagonal))
        kernel *= math.prod(math.gcd(a, modulus) for a in diagonal)
        method = 'exact_integer_Smith_kernel_count'
    period_kernel = math.prod(s)
    if kernel < period_kernel or kernel % period_kernel:
        raise AssertionError('column-period subgroup is not contained in the computed kernel')
    return dict(method=method, smith_or_field_diagonal=diagonal,
                full_residue_kernel_size=kernel, coordinate_period_kernel_size=period_kernel,
                distinct_readout_solutions_per_feasible_target=kernel // period_kernel,
                readouts_unique=kernel == period_kernel)


def exact_support_distance(use, selected):
    """A linear no-good which does NOT eliminate larger supports."""
    chosen = set(map(int, selected))
    if any(i < 0 or i >= len(use) for i in chosen):
        raise ValueError('support index outside the master dictionary')
    return sum((1 - v) if i in chosen else v for i, v in enumerate(use))


def chart_from_solution(parent, bits, C, truth, T, scales, values):
    m = parent['modulus']
    W = np.rint(values).astype(np.int64)
    if np.any(abs(values - W) > 1e-6) or np.any(C[1:] @ W % m != T[1:]):
        raise ValueError('numeric master incumbent failed exact residue replay')
    physical = W * scales[:, None] % m
    selected = np.flatnonzero(np.any(physical != 0, axis=1))
    if not 0 < len(selected) <= 15:
        return None, selected, W
    offsets = (T[0] - C[0, selected] @ W[selected]) % m
    new_bits = truth[:, selected]
    old = (np.asarray([parent['left_offset'], parent['right_offset']]) + bits @
           np.asarray(list(zip(parent['left_weights'], parent['right_weights'])))) % m
    if np.any((offsets + new_bits @ physical[selected]) % m != old):
        raise AssertionError('joint support readouts lost source arithmetic')
    mapped = sorted({sum(int(v) << j for j, v in enumerate(row)) for row in new_bits})
    proposal = dict(modulus=m, proposed_variables=len(selected),
                    source_variables=parent['variables'],
                    source_fingerprint=inverse_leaf_fingerprint(parent),
                    left_offset=int(offsets[0]), right_offset=int(offsets[1]),
                    left_weights=physical[selected, 0].tolist(),
                    right_weights=physical[selected, 1].tolist(),
                    mapped_source_zero_words=mapped,
                    construction_type='joint_dictionary_support_with_exact_separator_feedback',
                    source_coordinate_hypothesis_words=verify_shared_leaf(parent)['all_zero_words'],
                    selected_dictionary_indices=selected.tolist(),
                    selected_scaled_dictionary_coefficients=C[:, selected].tolist(),
                    selected_dictionary_scales=scales[selected].tolist(),
                    exact_modular_readout_coefficients=W[selected].tolist(),
                    source_preserving_fixed_code_class=True, separator_constructed=False)
    return canonical_chart(proposal), selected, W


def replay(record, dictionary_data=None):
    """Rebuild arithmetic, uniqueness and every learned separator cut exactly."""
    parent = record['source_parent']
    verify_shared_leaf(parent)
    data = dictionary_data or source_dictionary(parent, record.get('maximum_dictionary', 4096),
        maximum_rank=record.get('maximum_rank',16))
    bits, C, truth, T, scales, metadata = data
    # JSON object keys are strings after a checkpoint round-trip; dyadic
    # minimum-scale histograms use integer keys before serialization.
    if json.loads(json.dumps(metadata)) != json.loads(json.dumps(record['dictionary'])):
        raise ValueError('source dictionary changed before feedback replay')
    geometry_cuts=record.get('semantic_support_cut_bank',[])
    if record.get('prime_geometry_global_variable_lower_bound')is not None:
        from compiler.prime_inverse_cube_geometry import prime_inverse_variable_lower_bound,replay_support_cut
        if record['prime_geometry_global_variable_lower_bound']!=prime_inverse_variable_lower_bound(parent['modulus']):
            raise ValueError('global prime variable-count bound changed')
        decoded=(np.asarray([parent['left_offset'],parent['right_offset']])+bits@
            np.column_stack((parent['left_weights'],parent['right_weights'])))%parent['modulus']
        for cut in geometry_cuts:replay_support_cut(truth,decoded,parent['modulus'],cut)
    checked = 0
    for cut in record['exact_support_cuts']:
        row = record['records'][cut['record_index']]
        selected = row['selected_dictionary_indices']
        if selected != cut['support'] or not cut['excludes_exact_support_only']:
            raise ValueError('learned support differs from its certificate')
        W = np.zeros((C.shape[1], 2), dtype=np.int64)
        W[selected] = row['selected_readout_parameters']
        upper = parent['modulus'] // scales - 1
        if np.any(W < 0) or np.any(W > upper[:, None]):
            raise ValueError('readout parameters left their exact natural residue box')
        chart, actual, _ = chart_from_solution(parent, bits, C, truth, T, scales, W)
        if actual.tolist() != selected or chart_key(chart) != chart_key(row['chart']):
            raise ValueError('support chart arithmetic replay changed')
        uniqueness = unique_readout_certificate(C[1:, selected], scales[selected], parent['modulus'])
        if uniqueness != row['unique_readout_certificate'] or not uniqueness['readouts_unique']:
            raise ValueError('a support cut has nonunique residue readouts')
        _, F, _, valid = cube(chart)
        proofs = [r['exact_farkas'] for r in row['separator']['records'] if r.get('exact_farkas') is not None]
        if not proofs or not verify_farkas(proofs[0], F, (~valid).astype(np.int64), chart['mapped_source_zero_words']):
            raise ValueError('support cut lacks an exact fixed-code Farkas contradiction')
        checked += 1
    if record['candidate'] is not None:
        from scripts.audit_partial_alias_candidate import gray_audit
        candidate = record['candidate']
        audit = verify_shared_leaf(candidate)
        if gray_audit(candidate)['all_zero_words'] != audit['all_zero_words']:
            raise ValueError('independent positive integer audits disagree')
    return dict(exact_support_cuts_replayed=checked,
                verified_positive=record['candidate'] is not None,
                no_strict_superset_or_nonunique_readout_exclusion=not bool(geometry_cuts),
                exact_support_no_goods_preserve_all_strict_supersets=True,
                exact_semantic_support_family_cuts_replayed=len(geometry_cuts))


def fixed_code_cube_conflict(chart,*,seconds=.25,maximum_candidates=20000):
    """Cheap necessary QUBO test, NOT a Sidon/plane-free requirement.

    Four required zeros force a complementary parity half to zero. Reject
    only if that half has a decoded-invalid word. Harmless planes stay in.
    The eight-row quadratic identity is checked with integer arithmetic.
    """
    from scripts.generate_dyadic_parity_cube_cuts import cube_completion
    if not .01<=seconds<=2 or not 1<=maximum_candidates<=100000:
        raise ValueError('bounded source-cube screen required')
    care=chart['mapped_source_zero_words'];n=chart['variables'];m=chart['modulus']
    row=dict(transversal='all_source_mapped_zeros',care_words=care,
        exact_farkas=None,screen='exact_source_zero_quadratic_parity_cube',
        Sidon_condition_imposed=False,coefficient_cap_before_feasibility=False)
    if len(care)<4 or len(care)>1024:
        row.update(candidates_examined=0,screen_complete=False);return row
    started=time.monotonic();words=np.asarray(care,dtype=np.int64)
    first,second=np.triu_indices(len(words),1);diff=words[first]^words[second]
    order=np.argsort(diff,kind='stable');first=first[order];second=second[order];diff=diff[order]
    edges=np.r_[0,np.flatnonzero(diff[1:]!=diff[:-1])+1,len(diff)]
    checked=0;seen=set();complete=True
    for begin,end in zip(edges[:-1],edges[1:]):
        if end-begin<2:continue
        for j in range(begin,end):
            for k in range(j+1,end):
                if checked>=maximum_candidates or time.monotonic()-started>=seconds:
                    complete=False;break
                selected=tuple(sorted((int(first[j]),int(second[j]),int(first[k]),int(second[k]))))
                if len(set(selected))!=4 or selected in seen:continue
                seen.add(selected);checked+=1
                zero=[care[i]for i in selected];gap=cube_completion(zero)
                if gap is None:continue
                bits,F=features(gap,n)
                X=(chart['left_offset']+bits.astype(np.int64)@np.asarray(chart['left_weights']))%m
                Y=(chart['right_offset']+bits.astype(np.int64)@np.asarray(chart['right_weights']))%m
                rhs=int(np.count_nonzero(X*Y%m!=1))
                if not rhs:continue
                _,Z=features(zero,n)
                if np.any(F.sum(axis=0,dtype=np.int64)!=Z.sum(axis=0,dtype=np.int64)):
                    raise AssertionError('source parity-cube quadratic identity failed')
                row['exact_farkas']=dict(inequality_weights=[(int(w),1)for w in gap],
                    equality_weights=[(i,-1)for i in selected],positive_rhs=rhs)
                row.update(candidates_examined=checked,screen_complete=False,
                    seconds=time.monotonic()-started,zero_words=zero,gap_words=list(gap))
                return row
            if not complete:break
        if not complete:break
    row.update(candidates_examined=checked,screen_complete=complete,seconds=time.monotonic()-started)
    return row


def recover_fixed_code_conflict(chart,env,seconds=2):
    """Fallback only after ordinary reconstruction fails; never a numeric cut."""
    import gurobipy as gp
    from scripts.search_dyadic_sat_lp_any import recover_farkas_conflict
    if not .05<=seconds<=5:raise ValueError('bounded fallback LP budget required')
    _,F,_,valid=cube(chart);bounds=(~valid).astype(np.int64)
    care=chart['mapped_source_zero_words'];started=time.monotonic()
    row=dict(transversal='all_source_mapped_zeros',care_words=care,
        recovery_fallback='bounded_exact_support_kernel_after_ordinary_reconstruction',
        exact_farkas=None,coefficient_cap_before_feasibility=False)
    with gp.Model('recover_fixed_code_exact_conflict',env=env)as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=.8;model.Params.Method=1
        model.Params.FeasibilityTol=1e-9;model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
        model.Params.TimeLimit=seconds
        q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY)
        gaps=model.addMConstr(F.astype(float),q,'>',bounds.astype(float))
        zeros=model.addMConstr(F[care].astype(float),q,'=',np.zeros(len(care)))
        model.setObjective(0);model.optimize();row['feasibility_status']=int(model.Status)
        if model.Status==gp.GRB.INFEASIBLE:
            conflict=recover_farkas_conflict(F,bounds,F,np.asarray(care,dtype=np.int64),
                gaps.FarkasDual,zeros.FarkasDual,kernel_support_limit=128,kernel_feature_limit=128)
            if conflict is not None:
                positions={word:i for i,word in enumerate(care)}
                proof=dict(inequality_weights=list(zip(conflict['gap_rows'],conflict['gap_weights'])),
                    equality_weights=[(positions[w],v)for w,v in zip(conflict['zero_rows'],conflict['zero_weights'])],
                    positive_rhs=conflict['strict_integer_contradiction'])
                if not verify_farkas(proof,F,bounds,care):raise AssertionError('fallback exact conflict failed replay')
                row.update(exact_farkas=proof,exact_conflict_recovery_method=conflict['recovery_method'])
    row['seconds']=time.monotonic()-started
    return row


def run(parent, output, *, seconds=60, iterations=24, maximum_dictionary=4096,
        maximum_rank=16,seed_proposals=(), resume=None):
    import gurobipy as gp
    if output.exists() or not 1 <= seconds <= 120 or not 1 <= iterations <= 64:
        raise ValueError('fresh output and finite master/LP budgets required')
    audit = verify_shared_leaf(parent)
    started = time.monotonic()
    deadline = started + seconds
    m, n = parent['modulus'], parent['variables']
    bits, C, truth, T, scales, metadata = source_dictionary(parent, maximum_dictionary,
        maximum_rank=maximum_rank)
    V, target = C[1:], T[1:]
    d = C.shape[1]
    upper = m // scales - 1
    seed = np.zeros((d, 2), dtype=np.int64)
    for i, weights in enumerate(zip(parent['left_weights'], parent['right_weights'])):
        phase = int(bits[0, i])
        hits = np.flatnonzero(np.all(truth == (bits[:, i] ^ phase)[:, None], axis=0) & (scales == 1))
        if not len(hits):
            raise ValueError('source warm-start literal missing from bounded dictionary')
        seed[hits[0]] = (seed[hits[0]] + (1 - 2 * phase) * np.asarray(weights)) % m
    if np.any(V @ seed % m != target):
        raise AssertionError('source warm start is not a residue solution')
    original_source_support=set(np.flatnonzero(np.any(seed!=0,axis=1)).tolist())
    global_lower=(audit['unit_pairs']-1).bit_length()
    geometry_cuts=[];geometry_census=None;prime_lower=None
    if isprime(m)and m>2:
        from compiler.prime_inverse_cube_geometry import prime_inverse_variable_lower_bound,support_cuts
        prime_lower=prime_inverse_variable_lower_bound(m);global_lower=max(global_lower,prime_lower)
        if len(bits)<=64 and truth.shape[1]<=256:
            decoded=(np.asarray([parent['left_offset'],parent['right_offset']])+bits@
                np.column_stack((parent['left_weights'],parent['right_weights'])))%m
            if len(set(map(int,decoded[:,0])))==len(decoded):
                geometry_cuts,geometry_census=support_cuts(truth,decoded,m)
                if any(not original_source_support.intersection(c['resolving_dictionary_indices'])for c in geometry_cuts):
                    raise AssertionError('semantic necessary cut rejected the verified source QUBO')
    seed_count = 0
    for path in seed_proposals:
        for point in json.loads(path.read_bytes())['proposals']:
            if point['source_fingerprint'] != inverse_leaf_fingerprint(parent):
                continue
            selected = point.get('selected_dictionary_indices', [])
            if (not selected or len(set(selected)) != len(selected) or
                    any(not 0 <= j < d for j in selected)):
                continue
            if (point.get('selected_scaled_dictionary_coefficients') != C[:, selected].tolist() or
                    point.get('selected_dictionary_scales') != scales[selected].tolist()):
                continue
            trial = np.zeros_like(seed)
            values = np.asarray(point['exact_modular_readout_coefficients'])
            if (values.shape != (len(selected), 2) or values.dtype.kind not in 'biu' or
                    np.any(values < 0) or np.any(values > upper[selected, None])):
                raise ValueError('saved arithmetic seed left its exact residue box')
            trial[selected] = values
            if np.any(V @ trial % m != target):
                raise ValueError('saved arithmetic seed failed exact readout identity')
            seed_count += 1
            if np.count_nonzero(np.any(trial != 0, axis=1)) < np.count_nonzero(np.any(seed != 0, axis=1)):
                seed = trial
    records, cuts, candidate = [], [], None
    if resume is not None:
        previous = json.loads(resume.read_bytes())
        if inverse_leaf_fingerprint(previous['source_parent']) != inverse_leaf_fingerprint(parent):
            raise ValueError('resume parent changed')
        replay(previous, (bits, C, truth, T, scales, metadata))
        if previous['candidate'] is not None:
            raise ValueError('resolved positive does not need a continuation')
        records = copy.deepcopy(previous['records'])
        cuts = copy.deepcopy(previous['exact_support_cuts'])
        # Preserve the actual unresolved arithmetic incumbent across restarts,
        # not only older external proposal seeds. Exact replay precedes reuse.
        blocked={tuple(c['support'])for c in cuts}
        for row in reversed(records):
            selected=row.get('selected_dictionary_indices')
            if not selected or tuple(selected)in blocked or 'selected_readout_parameters'not in row:continue
            trial=np.zeros_like(seed);trial[selected]=np.asarray(row['selected_readout_parameters'],dtype=np.int64)
            if np.any(trial<0)or np.any(trial>upper[:,None])or np.any(V@trial%m!=target):
                raise ValueError('unresolved arithmetic checkpoint failed exact residue replay')
            if np.count_nonzero(np.any(trial!=0,axis=1))<=np.count_nonzero(np.any(seed!=0,axis=1)):
                seed=trial
            break
    resumed_cut_count = len(cuts)
    support_budget = min(n - 1, 15)
    seed_support = int(np.count_nonzero(np.any(seed != 0, axis=1)))
    seed_indices=set(np.flatnonzero(np.any(seed!=0,axis=1)).tolist())
    seed_satisfies_geometry=all(seed_indices.intersection(c['resolving_dictionary_indices'])for c in geometry_cuts)
    print(m,'semantic-family-cuts',len(geometry_cuts),'global-variable-lower-bound',global_lower,flush=True)
    stop = 'finite_budget_not_infeasibility'

    def report():
        return dict(format='cryptoqubo.exact-support-separator-feedback.v1',
                    status=stop, source_parent=parent, dictionary=metadata,
                    records=records, exact_support_cuts=cuts, candidate=candidate,
                    maximum_dictionary=maximum_dictionary,
                    maximum_rank=maximum_rank,
                    prime_geometry_global_variable_lower_bound=prime_lower,
                    semantic_support_cut_bank=geometry_cuts,semantic_support_cut_census=geometry_census,
                    warm_start_satisfies_semantic_cube_cuts=seed_satisfies_geometry,
                    verified_arithmetic_seed_points=seed_count,
                    initial_seed_support=seed_support, physical_support_budget=support_budget,
                    warm_start_within_reduction_budget=seed_support <= support_budget,
                    resumed_exact_support_cuts=resumed_cut_count,
                    seconds=time.monotonic() - started,
                    source_preserving_fixed_code_class_only=True,
                    strict_support_supersets_NOT_excluded=not bool(geometry_cuts),
                    exact_support_no_goods_preserve_all_strict_supersets=True,
                    semantic_family_exclusions_have_exact_source_quartet_certificates=True,
                    coefficient_cap_before_feasibility=False,
                    master_variables_are_NOT_physical_QUBO_auxiliaries=True,
                    public_catalog_mutated=False, uniform_linear_recurrence_proved=False,
                    global_minimality_proved=False)

    if support_budget<global_lower:
        stop='exact_prime_variable_lower_bound_already_attained_by_parent'
        result=report();result['independent_replay']=replay(result,(bits,C,truth,T,scales,metadata))
        atomic_json(output,result);return result
    with gp.Env(params={'OutputFlag': 0, 'ThreadLimit': 1}) as env:
        with gp.Model('dictionary_support_with_exact_separator_feedback', env=env) as model:
            model.Params.Threads = 1
            model.Params.SoftMemLimit = .8
            model.Params.FeasibilityTol = model.Params.IntFeasTol = 1e-9
            model.Params.MIPFocus = 1
            W = model.addMVar((d, 2), lb=0, ub=np.repeat(upper[:, None], 2, axis=1), vtype=gp.GRB.INTEGER)
            use = model.addMVar(d, vtype=gp.GRB.BINARY)
            model.addConstr(W <= upper[:, None] * use[:, None])
            model.addConstr(W.sum(axis=1) >= use)
            quotient = model.addMVar(target.shape, lb=0,
                                    ub=np.repeat(((V @ upper) // m)[:, None], 2, axis=1), vtype=gp.GRB.INTEGER)
            model.addConstr(V.astype(float) @ W == target.astype(float) + m * quotient)
            model.addConstr(use.sum() >= global_lower)
            model.addConstr(use.sum() <= support_budget)
            for cut in geometry_cuts:
                model.addConstr(gp.quicksum(use[j]for j in cut['resolving_dictionary_indices'])>=1)
            model.setObjective(use.sum())
            if seed_support <= support_budget and seed_satisfies_geometry:
                W.Start = seed
                use.Start = np.any(seed != 0, axis=1).astype(float)
                quotient.Start = (V @ seed - target) // m
            for cut in cuts:
                model.addConstr(exact_support_distance(use.tolist(), cut['support']) >= 1)
            first_iteration = len(records)
            for iteration in range(first_iteration, first_iteration + iterations):
                remaining = deadline - time.monotonic()
                if remaining <= .1:
                    break
                model.Params.TimeLimit = min(3, remaining)
                model.optimize()
                row = dict(iteration=iteration, master_numeric_status=int(model.Status),
                           master_numeric_support_bound=float(model.ObjBound),
                           master_solutions=int(model.SolCount))
                records.append(row)
                if not model.SolCount:
                    if model.Status == gp.GRB.INFEASIBLE:
                        stop = 'numeric_master_exhausted_NO_portable_global_claim'
                        break
                    atomic_json(output, report())
                    continue
                chart, selected, values = chart_from_solution(parent, bits, C, truth, T, scales, W.X)
                row['selected_dictionary_indices'] = selected.tolist()
                row['selected_readout_parameters'] = values[selected].tolist()
                if chart is None or len(selected) >= n:
                    stop = 'no_smaller_dense_master_incumbent_NOT_infeasibility'
                    break
                row['chart'] = chart
                uniqueness = unique_readout_certificate(V[:, selected], scales[selected], m)
                row['unique_readout_certificate'] = uniqueness
                screen=fixed_code_cube_conflict(chart)
                if screen['exact_farkas']is not None:
                    separation=dict(status='exact_fixed_source_cube_obstruction',chart=chart,
                        records=[screen],candidate=None,unrestricted_ANY_infeasibility_NOT_claimed=True)
                else:
                    from scripts.solve_active_native_chart import solve as active_solve
                    remaining=deadline-time.monotonic()
                    if remaining<.1:break
                    active=active_solve(chart,env,seconds=min(5,remaining))
                    row_proof=dict(transversal='all_source_mapped_zeros',care_words=active['required_zero_words'],
                        exact_farkas=active['exact_farkas'],coefficient_cap_before_feasibility=False,
                        feasibility_status=active['iterations'][-1]['status']if active['iterations']else None,
                        feasibility_runtime=active['seconds'],
                        initial_feasibility_strategy='active_constraints_with_complete_cube_separation')
                    separation=dict(status=active['status'],chart=chart,records=[row_proof],
                        candidate=active['candidate'],active_constraint_feasibility=active,
                        unrestricted_ANY_infeasibility_NOT_claimed=True)
                    separation['source_cube_screen_without_conflict']=screen
                row['separator'] = separation
                if separation['candidate'] is not None:
                    candidate = separation['candidate']
                    stop = 'independently_integer_verified_smaller_leaf'
                    break
                proofs = [r['exact_farkas'] for r in separation['records'] if r.get('exact_farkas') is not None]
                if (not proofs and any(r.get('feasibility_status')==gp.GRB.INFEASIBLE for r in separation['records'])
                        and deadline-time.monotonic()>.1):
                    recovered=recover_fixed_code_conflict(chart,env,min(2,deadline-time.monotonic()))
                    separation['records'].append(recovered)
                    if recovered['exact_farkas'] is not None:proofs=[recovered['exact_farkas']]
                if not proofs or not uniqueness['readouts_unique']:
                    stop = ('unresolved_separator_NO_cut' if not proofs else
                            'exact_chart_negative_but_nonunique_readouts_NO_support_cut')
                    break
                _, F, _, valid = cube(chart)
                if not verify_farkas(proofs[0], F, (~valid).astype(np.int64), chart['mapped_source_zero_words']):
                    raise AssertionError('support cut has no exact separator contradiction')
                cuts.append(dict(record_index=iteration, support=selected.tolist(),
                                 fixed_code_Farkas_replayed=True,
                                 unique_readouts_replayed=True,
                                 excludes_exact_support_only=True))
                model.addConstr(exact_support_distance(use.tolist(), selected) >= 1)
                atomic_json(output, report())
                print(m, iteration, len(selected), 'exact_support_cut', flush=True)
    result = report()
    result['independent_replay'] = replay(result, (bits, C, truth, T, scales, metadata))
    atomic_json(output, result)
    print(m, stop, 'cuts', len(cuts), 'candidate', None if candidate is None else metrics(candidate), flush=True)
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--modulus', type=int, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=60)
    p.add_argument('--iterations', type=int, default=24)
    p.add_argument('--seed-proposals', type=Path, action='append', default=[])
    p.add_argument('--resume', type=Path)
    p.add_argument('--maximum-rank',type=int,default=16)
    p.add_argument('--legacy-source',action='store_true')
    a = p.parse_args()
    if a.legacy_source:
        from scripts.seed_verified_disjoint_inverse_parents import literal_parent
        from sat_qubo.modular_cache import load_modular_cache
        parent=literal_parent(a.modulus,load_modular_cache()[a.modulus,1,False])
    else:parent=compile_shared_inverse_leaf(a.modulus)
    run(parent, a.output, seconds=a.seconds, iterations=a.iterations,maximum_rank=a.maximum_rank,
        seed_proposals=a.seed_proposals, resume=a.resume)

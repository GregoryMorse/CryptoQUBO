"""Change complete zero charts using certificate-ranked complementary pairs.

This is a fixed-radix search, not an all-prime constructor. Release a WHOLE
complementary semantic pair, keeping its necessary E>=0 rows. Reuse the full
learned arithmetic cut pool and a warm LP basis. Only restored, complete
charts receive full-cube screening. The constant is never part of max-Q.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.fixed_chart_coefficient_dual import verify as verify_dual
from scripts.polish_streaming_fixed_leaf import (
    atomic_json, common_denominator_candidates, features, physical_score,
    score, separate, side_residues, thresholds)
from scripts.search_modular_transversal_pivots import semantic_groups
from sat_qubo.modular_cache import load_modular_cache


def ranked_pairs(selected, zero_weights, width):
    """A pair's SUM is invariant to redistributing its even-energy dual weight."""
    mask = (1 << width)-1; selected = set(selected)
    if any((mask ^ w) not in selected for w in selected):
        raise ValueError('complete complement-closed required zero chart needed')
    weights = dict(zero_weights)
    if len(weights) != len(zero_weights) or not set(weights) <= selected:
        raise ValueError('distinct source-bound zero multipliers needed')
    return sorted((weights.get(w, 0)+weights.get(mask ^ w, 0), w, mask ^ w)
                  for w in selected if w < (mask ^ w))


def replace_pair(selected, old_pair, word, width):
    mask = (1 << width)-1
    if not set(old_pair) <= set(selected) or (old_pair[0] ^ old_pair[1]) != mask:
        raise ValueError('actual complementary selected pair required')
    result = sorted((set(selected)-set(old_pair)) | {word, mask ^ word})
    if len(result) != len(selected):
        raise ValueError('replacement collapsed the complete chart')
    return tuple(result)


def extended_constraint_basis(original, names):
    """Keep the original basis and append basic slacks for new global cuts."""
    if not set(original) <= set(names):
        raise ValueError('an original LP constraint was unexpectedly removed')
    return [original.get(name, 0) for name in names]


def equal_weight_neighbors(word, left, right, modulus):
    """Elementary decoder-preserving transpositions within either operand."""
    result = set()
    for offset, weights in ((0, left), (len(left), right)):
        for i in range(len(weights)):
            for j in range(i+1, len(weights)):
                a, b = offset+i, offset+j
                if ((weights[i]-weights[j]) % modulus == 0
                        and ((word >> a) & 1) != ((word >> b) & 1)):
                    result.add(word ^ (1 << a) ^ (1 << b))
    return sorted(result)


def run(catalog, relaxation, dual, output, *, seconds=90, pairs=12,
        proposals=3, query_seconds=2, pair_start=0, retained_cuts=None,
        replacement_family='all', maximum_numeric_bound=None):
    import gurobipy as gp
    if (output.exists() or not 15 <= seconds <= 120 or not 1 <= pairs <= 39
            or not 1 <= proposals <= 6 or not .25 <= query_seconds <= 8
            or not 0 <= pair_start < 39):
        raise ValueError('fresh bounded chart search required')
    if replacement_family not in ('all', 'equal-weight-swap'):
        raise ValueError('unknown replacement family')
    start = time.monotonic(); deadline = start+seconds
    prior = json.loads(relaxation.read_text()); proof = json.loads(dual.read_text())
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    p = prior['modulus']; L = prior['left_basis']; R = prior['right_basis']; n = len(L)+len(R)
    selected = tuple(prior['selected_words']); mask = (1 << n)-1
    if (n > 20 or p not in (71, 73, 79) or proof['source_sha256'] != sha(relaxation)
            or proof['required_zero_words'] != list(selected)
            or proof['left_basis'] != L or proof['right_basis'] != R):
        raise ValueError('matching reviewed native prime chart and exact dual needed')
    exact = verify_dual(proof['exact_certificate'], L, R, p, selected)
    if exact != proof['exact_replay']:
        raise ValueError('coefficient certificate replay failed')
    e = load_modular_cache(catalog)[p, 1, False]; best = tuple(e[6])
    if list(e[2]) != L or list(e[3]) != R or e[4] or e[7]:
        raise ValueError('unchanged zero-offset disjoint zero-auxiliary decoder needed')
    left = side_residues(L, p); right = side_residues(R, p)
    if set(map(int, left)) != set(range(p)) or set(map(int, right)) != set(range(p)):
        raise ValueError('incomplete operand interface')
    groups = semantic_groups(left, right, p); _, Z = features(selected, n); Z = Z.astype(np.int64)
    if (np.any(thresholds(selected, left, right, len(L), p, 1))
            or len(selected) != len(groups)
            or len({int(left[w & ((1 << len(L))-1)]) for w in selected}) != len(groups)
            or np.any(Z @ np.asarray(best))):
        raise ValueError('current benchmark is not on this complete zero chart')
    bad, audit = separate(best, left, right, p, 1, exact=True, deadline=deadline)
    if bad is None or bad or audit['status'] != 'verified':
        raise ValueError('source full-cube integer audit failed')
    pair_order = ranked_pairs(selected, proof['exact_certificate']['zero_weights'], n)
    known = set(prior['known_constraint_words']) | set(selected)
    if retained_cuts:
        extra = json.loads(retained_cuts.read_text())
        if (extra['modulus'] != p or extra['left_basis'] != L
                or extra['right_basis'] != R):
            raise ValueError('retained arithmetic cuts use a different decoder')
        known.update(extra['valid_constraint_words'])
    # Every other arithmetic representative must remain nonnegative, even
    # when it is not chosen as the zero for its semantic fibre.
    known.update(w for group in groups.values() for w in group)
    if len(known) > 60000:
        raise ValueError('bounded shared row pool exceeded')
    report = dict(format='cryptoqubo.modular-transversal-pivots.v1',
        candidate_origin='exact-dual-ranked-complementary-pair-chart-search',
        modulus=p, target=1, mode='product', left_basis=L, right_basis=R,
        variables=n, auxiliary_bits=0, left_offset=0, right_offset=0,
        source_catalog_sha256=sha(catalog), source_relaxation_sha256=sha(relaxation),
        source_dual_sha256=sha(dual), exact_source_chart_bound=exact,
        baseline_score=score(best), physical_baseline_score=physical_score(best),
        original_selected=selected, pair_ranking=pair_order, records=[],
        coefficients=best, verification=audit, best_numeric_chart=None,
        best_numeric_coefficients=None, best_numeric_bound=None,
        score_excludes_constant=True, all_arithmetic_representatives_nonnegative=True,
        pair_start=pair_start, restore_original_basis_before_each_release=True,
        replacement_family=replacement_family, maximum_numeric_bound=maximum_numeric_bound,
        public_catalog_mutated=False, uniform_linear_compiler_proved=False,
        status='searching_certificate_ranked_pair_charts')
    def save():
        report.update(coefficients=best, best_score=score(best), verification=audit,
            valid_constraint_words=sorted(known), seconds=time.monotonic()-start)
        atomic_json(output, report)
    save(); positions = {w: i for i, w in enumerate(selected)}
    with gp.Env(params={'OutputFlag': 0, 'ThreadLimit': 1}) as env, gp.Model(env=env) as m:
        m.Params.Threads = 1; m.Params.SoftMemLimit = 2
        m.Params.FeasibilityTol = 1e-9; m.Params.OptimalityTol = 1e-9
        m.Params.Method = 1; m.Params.DualReductions = 0
        q = m.addMVar(len(best), lb=-gp.GRB.INFINITY)
        radius = m.addVar(lb=0)
        m.addConstr(q[:-1] <= radius); m.addConstr(q[:-1] >= -radius)
        zero = m.addMConstr(Z.astype(float), q, '=', np.zeros(len(selected)))
        loaded = set()
        def add(words):
            fresh = sorted(set(map(int, words))-loaded)
            if not fresh:
                return False
            loaded.update(fresh); known.update(fresh)
            _, F = features(fresh, n)
            h = thresholds(fresh, left, right, len(L), p, 1)
            m.addMConstr(F.astype(float), q, '>', h.astype(float))
            return True
        add(known); m.setObjective(radius)
        def solve(record, stop, full_cube=False, improvement_bound=None):
            for iteration in range(12):
                remaining = stop-time.monotonic()
                if remaining < .1:
                    return None
                reserve = 1 if full_cube else .05
                m.Params.TimeLimit = max(.01, remaining-reserve)
                m.optimize()
                record.update(solver_status=int(m.Status), solver_solutions=int(m.SolCount),
                              active_rows=len(loaded), separation_rounds=iteration)
                if m.Status != gp.GRB.OPTIMAL:
                    return None
                point = q.X.copy(); record['numeric_bound'] = float(radius.X)
                if improvement_bound is not None and radius.X >= improvement_bound:
                    record['full_cube_skipped_by_numeric_bound'] = True
                    return None
                if not full_cube:
                    return point
                bad, check = separate(point, left, right, p, 1, deadline=stop)
                record['numeric_audit'] = check
                if bad is None:
                    return None
                if not bad:
                    return point
                if not add(bad):
                    return None
            return None
        init = dict(stage='initial_current_chart'); report['records'].append(init)
        point = solve(init, min(deadline-4, time.monotonic()+25), full_cube=True)
        if point is None:
            report['status'] = 'initial_LP_unresolved_NOT_infeasibility'; save(); return report
        reference = init['numeric_bound']; report['numeric_original_bound'] = reference; save()
        original_variables = m.getVars()
        original_vbasis = m.getAttr('VBasis', original_variables)
        original_cbasis = {c.ConstrName: c.CBasis for c in m.getConstrs()}
        for weight, first, second in pair_order[pair_start:pair_start+pairs]:
            if time.monotonic() >= deadline-4:
                break
            indices = [positions[first], positions[second]]
            for i in indices:
                zero[i].Sense = '>'
            # A preceding restored chart may leave an infeasible basis for
            # the old teacher. Do not pay its Phase I again on every query.
            # Original variables/rows remain; added arithmetic cuts receive
            # basic slacks. The initial point was globally cube-screened.
            m.update()
            m.setAttr('VBasis', original_variables, original_vbasis)
            current = m.getConstrs()
            m.setAttr('CBasis', current,
                      extended_constraint_basis(original_cbasis, [c.ConstrName for c in current]))
            m.Params.Method = 0
            row = dict(stage='release_pair', old_words=[first, second], exact_dual_pair_weight=weight)
            report['records'].append(row)
            relaxed = solve(row, min(deadline-4, time.monotonic()+query_seconds))
            if relaxed is not None and row['numeric_bound'] < reference-1e-5:
                label = int(left[first & ((1 << len(L))-1)])
                pool = (equal_weight_neighbors(first, L, R, p)
                        if replacement_family == 'equal-weight-swap' else
                        [w for w in groups[label] if w != first])
                if not pool:
                    for i in indices:
                        zero[i].Sense = '='
                    save(); continue
                _, F = features(pool, n); _, C = features([mask ^ w for w in pool], n)
                energies = (F.astype(float)+C.astype(float)) @ relaxed
                order = sorted(range(len(pool)), key=lambda i: (float(energies[i]), pool[i].bit_count(), pool[i]))
                for index in order[:proposals]:
                    if time.monotonic() >= deadline-4:
                        break
                    chart = replace_pair(selected, (first, second), pool[index], n)
                    if (np.any(thresholds(chart, left, right, len(L), p, 1))
                            or len({int(left[w & ((1 << len(L))-1)]) for w in chart}) != len(groups)):
                        raise ValueError('replacement chart lost semantic coverage')
                    _, extra = features([pool[index], mask ^ pool[index]], n)
                    restored = m.addMConstr(extra.astype(float), q, '=', np.zeros(2))
                    m.Params.Method = 1
                    trial = dict(stage='restore_with_alternative_pair', old_words=[first, second],
                                 new_words=[pool[index], mask ^ pool[index]],
                                 relaxed_pair_energy=float(energies[index]))
                    report['records'].append(trial)
                    try:
                        candidate = solve(trial, min(deadline-3, time.monotonic()+query_seconds+2),
                                          full_cube=True, improvement_bound=maximum_numeric_bound)
                        if candidate is None:
                            continue
                        _, eq = features(chart, n)
                        if np.max(np.abs(eq @ candidate)) > 1e-6:
                            raise ValueError('restored LP left its selected zero chart')
                        bound = physical_score(candidate)[0]
                        trial.update(selected_words=chart, continuous_coefficients=candidate.tolist())
                        if report['best_numeric_bound'] is None or bound < report['best_numeric_bound']:
                            report.update(best_numeric_chart=chart,
                                best_numeric_coefficients=candidate.tolist(), best_numeric_bound=float(bound))
                            save()
                        for integer in common_denominator_candidates(candidate, eq,
                                maximum=physical_score(best)[0], denominator_limit=32):
                            if physical_score(integer) >= physical_score(best):
                                continue
                            trial['raw_integer_candidate'] = integer; save()
                            bad, check = separate(integer, left, right, p, 1, exact=True, deadline=deadline)
                            trial['integer_audit'] = check
                            if bad is not None and not bad and check['status'] == 'verified':
                                best = integer; audit = check; save(); break
                    finally:
                        m.remove(restored); m.update()
            for i in indices:
                zero[i].Sense = '='
            save()
    report['status'] = ('verified_integer_gain_REQUIRES_independent_replay'
        if physical_score(best) < tuple(report['physical_baseline_score']) else
        'numeric_chart_candidates_only_NOT_integer_gains' if report['best_numeric_chart'] else
        'bounded_pair_search_no_new_chart_NOT_infeasibility')
    save()
    print(p, report['status'], report['best_numeric_bound'], report['seconds'], flush=True)
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('catalog', 'relaxation', 'dual', 'output'):
        parser.add_argument('--'+name, type=Path, required=True)
    parser.add_argument('--seconds', type=float, default=90)
    parser.add_argument('--pairs', type=int, default=12)
    parser.add_argument('--proposals', type=int, default=3)
    parser.add_argument('--query-seconds', type=float, default=2)
    parser.add_argument('--pair-start', type=int, default=0)
    parser.add_argument('--retained-cuts', type=Path)
    parser.add_argument('--replacement-family', choices=('all', 'equal-weight-swap'), default='all')
    parser.add_argument('--maximum-numeric-bound', type=float)
    a = parser.parse_args()
    run(a.catalog, a.relaxation, a.dual, a.output, seconds=a.seconds,
        pairs=a.pairs, proposals=a.proposals, query_seconds=a.query_seconds,
        pair_start=a.pair_start, retained_cuts=a.retained_cuts,
        replacement_family=a.replacement_family, maximum_numeric_bound=a.maximum_numeric_bound)

"""Exact-conflict SAT/LP synthesis of one unknown functional carry bit.

The arithmetic output bit is fixed on each promised parent row; its partner
is chosen freely. LP coefficients remain unbounded reals. Only an exactly
replayed integer Farkas ray may reject choices; a negative additionally needs
portable RUP replay. This is a promised-domain cell, not a full leaf proof.
"""
import hashlib
import json
import time
import copy
from contextlib import nullcontext
import numpy as np

from scripts.search_functional_two_state_parity import geometry, normalize_fixed_chart, check_rows
from scripts.search_dyadic_sat_lp_any import recover_farkas_conflict, verify_farkas_conflict, verify_rup_proof
from scripts.native_threshold_oracle import ThresholdOracle
from compiler.fiber_threshold_classes import verify_classifier_conflict


def context(parents, labels, output_rule='first_bit'):
    case = geometry(parents, labels, output_rule)
    if (not 1 <= case['rows'] <= 512 or case['n'] > 20
            or len(set(map(int, case['base_words']))) != case['rows']):
        raise ValueError('distinct bounded promised parent rows required')
    F = case['matrix'].astype(np.int64); rhs = case['threshold'].astype(np.int64)
    digest = hashlib.sha256(F.tobytes() + rhs.tobytes()).hexdigest()
    return case, F, rhs, digest


def reject_clause(proof, case):
    clause = []
    for index in proof['zero_rows']:
        row = index % case['rows']; code = index // case['rows']
        actual = (code % 2) ^ (code // 2) if case['output_rule'] == 'xor' else code % 2
        if actual != case['labels'][row]:
            raise ValueError('Farkas equality does not select the required arithmetic output')
        clause.append(-(row + 1) if code // 2 else row + 1)
    return sorted(set(clause), key=abs)


def response_classes(case):
    """One WLOG minimum-response classifier, not universal zero-label cuts.

    E(parent,p,1)-E(parent,p,0) is affine in(parent,p). Choosing its
    minimizing output with ties consistently0 supplies a strict threshold
    zero section whenever a QUBO exists. Other valid sections need not be
    separable. Row indices here address the conditional feature matrix.
    """
    rows = case['rows']; pairs = []
    selectors = {}
    for i, label in enumerate(case['labels']):
        first, second = int(label) * rows + i, (int(label) + 2) * rows + i
        pairs.append([first, second]); selectors[first] = -(i + 1); selectors[second] = i + 1
    classes = [dict(local_patterns=[0, 1], group_indices=list(range(rows)), words=pairs,
                    features=np.column_stack((np.ones(rows, dtype=np.int64), case['parents'], case['labels'])).tolist())]
    return classes, selectors


def search(parents, labels, env, *, hints=(), seconds=80, maximum_lps=256,
           fixed_choice=None, checkpoint=None, resume=None):
    import gurobipy as gp
    from pysat.solvers import Solver
    if not 1 <= seconds <= 120 or not 1 <= maximum_lps <= 10000:
        raise ValueError('finite binary-fiber LP budget required')
    case, F, rhs, digest = context(parents, labels)
    rows = case['rows']; base = [[-1]]  # Global NOT of the unused output is an exact cell symmetry.
    if fixed_choice is not None:
        if len(fixed_choice) != rows or any(v not in (0, 1) for v in fixed_choice) or fixed_choice[0]:
            raise ValueError('complete normalized fixed choice required')
        base += [[i + 1 if v else -(i + 1)] for i, v in enumerate(fixed_choice)]
    preferred = []
    for hint in hints:
        h = np.asarray(hint, dtype=np.int64)
        if h.shape != (rows,) or np.any((h != 0) & (h != 1)):
            raise ValueError('one Boolean hint per parent row required')
        preferred.append(h ^ h[0])
    report = dict(status='binary_fiber_budget_NOT_infeasibility', parents=np.asarray(parents).tolist(),
        labels=np.asarray(labels).tolist(), context_sha256=digest, base_clauses=base,
        exact_Farkas_conflicts=[], exact_classifier_conflicts=[], iterations=[], functional_result=None,
        strict_minimum_response_selector_WLOG=fixed_choice is None,
        coefficients_unbounded_before_feasibility=True, scope='two-output cell on these promised parent rows',
        fixed_choice_restriction=fixed_choice is not None, no_full_leaf_or_uniform_compiler_claim=True)
    report['fixed_choice'] = None if fixed_choice is None else list(map(int, fixed_choice))
    if resume is not None:
        replay(resume)
        if digest != resume['context_sha256'] or base != resume['base_clauses']:
            raise ValueError('cannot resume a different functional cell or choice grammar')
        if resume['status'] in ('integer_promised_domain_cell_found', 'exact_promised_domain_binary_fiber_infeasible'):
            return copy.deepcopy(resume)
        for name in ('exact_Farkas_conflicts', 'exact_classifier_conflicts', 'iterations'):
            report[name] = copy.deepcopy(resume.get(name, []))
        report['resumed_from_queries'] = len(report['iterations'])
    started = time.monotonic(); deadline = started + seconds
    classes, selectors = response_classes(case)
    loaded = [p['learned_clause'] for p in [*report['exact_Farkas_conflicts'], *report['exact_classifier_conflicts']]]
    prior_iterations = len(report['iterations']); last_checkpoint = started
    with Solver(name='g4', bootstrap_with=base + loaded, with_proof=True) as sat, (
            ThresholdOracle(env, classes, selectors) if fixed_choice is None else nullcontext(None)) as threshold:
        with gp.Model('one_unknown_carry_bit_unbounded_LP', env=env) as model:
            model.Params.Threads = 1; model.Params.SoftMemLimit = 1; model.Params.Method = 1
            model.Params.FeasibilityTol = 1e-9; model.Params.InfUnbdInfo = 1; model.Params.DualReductions = 0
            q = model.addMVar(F.shape[1], lb=-gp.GRB.INFINITY)
            gap = model.addMConstr(F.astype(float), q, gp.GRB.GREATER_EQUAL, rhs.astype(float))
            selected = np.asarray(case['labels'] * rows + np.arange(rows), dtype=np.int64)
            zero = model.addMConstr(F[selected].astype(float), q, gp.GRB.EQUAL, np.zeros(rows))
            model.setObjective(0); model.update(); equations = zero.tolist(); variables = q.tolist()
            for offset in range(maximum_lps):
                iteration = prior_iterations + offset
                if time.monotonic() >= deadline:
                    break
                if preferred and (iteration < len(preferred) or iteration % 16 == 0):
                    hint = preferred[iteration] if iteration < len(preferred) else preferred[0]
                    sat.set_phases([i + 1 if v else -(i + 1) for i, v in enumerate(hint)])
                sat.conf_budget(10000)
                answer = sat.solve_limited()
                if answer is None:
                    continue
                if answer is False:
                    lines = sat.get_proof() or []
                    report['RUP_lines'] = lines
                    report['RUP_replay'] = verify_rup_proof(base + [p['learned_clause'] for p in
                        [*report['exact_Farkas_conflicts'], *report['exact_classifier_conflicts']]], lines)
                    report['status'] = 'exact_promised_domain_binary_fiber_infeasible'
                    break
                positives = {v for v in sat.get_model() if v > 0}
                choice = np.asarray([int(i + 1 in positives) for i in range(rows)])
                new = (case['labels'] + 2 * choice) * rows + np.arange(rows)
                item = dict(iteration=iteration)
                report['iterations'].append(item)
                if threshold is not None:
                    check = threshold.check(0, new, deadline)
                    item['classifier_status'] = check['numeric_status']
                    proof = check.get('conflict')
                    if proof is not None:
                        verify_classifier_conflict(classes, proof, selectors)
                        sat.add_clause(proof['learned_clause'])
                        report['exact_classifier_conflicts'].append(proof)
                        item['exact_classifier_rejected_choices'] = len(proof['learned_clause'])
                        report['seconds'] = time.monotonic() - started
                        if checkpoint is not None and (iteration % 16 == 0 or time.monotonic() - last_checkpoint >= 2):
                            checkpoint(report); last_checkpoint = time.monotonic()
                        continue
                for i in np.flatnonzero(new != selected):
                    before, after = F[selected[i]], F[new[i]]
                    for j in np.flatnonzero(before != after):
                        model.chgCoeff(equations[i], variables[j], float(after[j]))
                selected = new
                model.Params.TimeLimit = min(3, max(.01, deadline - time.monotonic()))
                model.optimize()
                item.update(solver_status=model.Status, LP_seconds=float(model.Runtime))
                if model.Status == gp.GRB.INFEASIBLE:
                    proof = recover_farkas_conflict(F, rhs, F, selected, gap.FarkasDual, zero.FarkasDual,
                        kernel_support_limit=128, kernel_feature_limit=256)
                    if proof is None:
                        report['status'] = 'numeric_negative_without_exact_conflict_NOT_a_proof'
                        break
                    proof['strict_integer_contradiction'] = verify_farkas_conflict(F, rhs, F, proof, maximum_bigint_features=256)
                    proof['learned_clause'] = reject_clause(proof, case)
                    if not proof['learned_clause']:
                        raise AssertionError('empty equality conflict is not a binary choice rejection')
                    sat.add_clause(proof['learned_clause']); report['exact_Farkas_conflicts'].append(proof)
                    item['exact_rejected_choices'] = len(proof['learned_clause'])
                elif model.SolCount:
                    values = q.X
                    if np.any(F @ values < rhs - 1e-7) or np.any(np.abs(F[selected] @ values) > 1e-6):
                        report['status'] = 'numeric_tolerance_failure_NOT_a_proof'; break
                    result = normalize_fixed_chart(case, choice, env, values=values)
                    if result.get('status') == 'integer_functional_sat' and not check_rows(case, result['coefficients'], result['selection']):
                        raise AssertionError('integer functional recovery failed')
                    report['functional_result'] = result
                    report['status'] = ('integer_promised_domain_cell_found' if result.get('status') == 'integer_functional_sat'
                                        else 'continuous_promised_domain_cell_without_integer_recovery')
                    break
                else:
                    report['status'] = 'LP_deadline_without_feasibility_decision'; break
                report['seconds'] = time.monotonic() - started
                if checkpoint is not None and (iteration % 16 == 0 or time.monotonic() - last_checkpoint >= 2):
                    checkpoint(report); last_checkpoint = time.monotonic()
    report['seconds'] = time.monotonic() - started
    report['replay'] = replay(report)
    return report


def replay(report):
    case, F, rhs, digest = context(report['parents'], report['labels'])
    if digest != report['context_sha256']:
        raise ValueError('binary-fiber promised domain changed')
    expected_base = [[-1]]
    if report['fixed_choice_restriction']:
        choice = report.get('fixed_choice')
        if choice is None:
            # Old sealed fixed-control reports explicitly recorded every unit.
            units = report['base_clauses'][1:]
            if len(units) != case['rows'] or any(len(c) != 1 or abs(c[0]) != i + 1 for i, c in enumerate(units)):
                raise ValueError('fixed-choice control grammar changed')
            choice = [int(c[0] > 0) for c in units]
        if len(choice) != case['rows'] or any(v not in (0, 1) for v in choice) or choice[0]:
            raise ValueError('fixed-choice control is not normalized')
        expected_base += [[i + 1 if v else -(i + 1)] for i, v in enumerate(choice)]
    if report['base_clauses'] != expected_base or report['strict_minimum_response_selector_WLOG'] == report['fixed_choice_restriction']:
        raise ValueError('binary-fiber choice grammar silently narrowed or changed')
    for proof in report['exact_Farkas_conflicts']:
        if verify_farkas_conflict(F, rhs, F, proof, maximum_bigint_features=256) != proof['strict_integer_contradiction'] or reject_clause(proof, case) != proof['learned_clause']:
            raise ValueError('binary-fiber exact conflict changed')
    classes, selectors = response_classes(case)
    for proof in report.get('exact_classifier_conflicts', []):
        if not report['strict_minimum_response_selector_WLOG'] or report['fixed_choice_restriction']:
            raise ValueError('threshold cuts cannot restrict an arbitrary fixed zero section')
        verify_classifier_conflict(classes, proof, selectors)
    result = report.get('functional_result')
    if result is not None and result.get('status') == 'integer_functional_sat':
        if not check_rows(case, result['coefficients'], result['selection']):
            raise ValueError('binary-fiber positive changed')
    if report['status'] == 'exact_promised_domain_binary_fiber_infeasible':
        verify_rup_proof(report['base_clauses'] + [p['learned_clause'] for p in
            [*report['exact_Farkas_conflicts'], *report.get('exact_classifier_conflicts', [])]], report['RUP_lines'])
    return dict(exact_conflicts=len(report['exact_Farkas_conflicts']),
        exact_WLOG_classifier_conflicts=len(report.get('exact_classifier_conflicts', [])),
        integer_promised_domain_positive=result is not None and result.get('status') == 'integer_functional_sat',
        full_leaf_NOT_proved_here=True)


def repair_promised_domain(case, bare, domain, raw_width):
    """Exact integer extension outside a deterministic retained-parent DAG.

    The parent domain must vanish on exactly the stated parent rows and both
    output bits. No assumption about its off-domain minimum is made beyond
    directly checked nonnegative integer energy.
    """
    from scripts.search_functional_two_state_parity import sparse_energy
    n, d = case['n'], case['d']
    if (not 1 <= raw_width <= d or case['rows'] != 1 << raw_width or n > 20
            or sum(map(abs, bare)) + sum(map(abs, domain)) >= 2**50
            or any(type(v) is not int for v in [*bare, *domain])):
        raise ValueError('bounded deterministic raw-input cell required')
    raw = case['parents'][:, :raw_width] @ (1 << np.arange(raw_width))
    if not np.array_equal(raw, np.arange(1 << raw_width)):
        raise ValueError('parent rows must be in complete raw-input word order')
    weight = 0; inside_words = []
    for start in range(0, 1 << n, 16384):
        words = np.arange(start, min(start + 16384, 1 << n), dtype=np.uint64)
        p = sparse_energy(domain, n, words); e = sparse_energy(bare, n, words)
        if np.any(p < 0):
            raise ValueError('parent domain is negative')
        inside_words.extend(map(int, words[p == 0]))
        outside = p > 0
        if np.any(outside):
            weight = max(weight, int(np.max((p[outside] - e[outside]) // p[outside])))
    if inside_words != sorted(map(int, case['all_words'])):
        raise ValueError('parent domain zero set is not exactly the promised domain')
    q = [int(a + weight * b) for a, b in zip(bare, domain)]
    if sum(map(abs, q)) >= 2**55:
        raise ValueError('repaired polynomial exceeds the exact arithmetic budget')
    zeros = []; covered = set(); gap = None
    for start in range(0, 1 << n, 16384):
        words = np.arange(start, min(start + 16384, 1 << n), dtype=np.uint64)
        energy = sparse_energy(q, n, words)
        raw = (words & ((1 << raw_width) - 1)).astype(np.int64)
        correct = (words & ((1 << d) - 1)) == case['base_words'][raw]
        valid = correct & (((words >> d) & 1) == case['labels'][raw])
        if np.any(energy < 0) or np.any(energy[~valid] < 1):
            raise ValueError('full repaired cell positivity or functional gap failed')
        for word in words[energy == 0]:
            zeros.append(int(word)); covered.add(int(word) & ((1 << raw_width) - 1))
        if np.any(~valid):
            value = int(energy[~valid].min()); gap = value if gap is None else min(gap, value)
    if covered != set(range(1 << raw_width)):
        raise ValueError('repaired cell lost a promised input fiber')
    return q, dict(assignments=1 << n, zero_words=zeros, invalid_gap=gap,
        covered_parent_rows=len(covered), parent_domain_weight=weight,
        integer_arithmetic=True, complete_parent_domain_zero_set_checked=True)

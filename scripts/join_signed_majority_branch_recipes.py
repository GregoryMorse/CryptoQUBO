"""Globally join finite signed-majority branch carry recipes, LP first.

Reuses only UNIVERSAL QUBO Farkas conflicts from the broad ANY search, never
its WLOG threshold-selector cuts. Candidate bitsets are bounded before any
allocation. Try affine low-bit phase rules first. No branch energy is gated
or summed to fake a joined QUBO: a fresh global conditional LP must close.
"""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
import numpy as np
from compiler.branch_carry_recipes import pack_recipes, carry_choices, reject_matching_choices, affine_phase_rules
from compiler.binary_fiber_cell_lp import context, repair_promised_domain, reject_clause
from scripts.screen_signed_majority_branch_recipes import replay as replay_branches
from scripts.retire_shared_half_state_triple import make_case
from scripts.search_functional_two_state_parity import normalize_fixed_chart
from scripts.search_dyadic_sat_lp_any import recover_farkas_conflict, verify_farkas_conflict, verify_rup_proof
from scripts.probe_shared_counted_state_cell import instantiate
from scripts.publish_compact_ternary_frontier import independent_check
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint, metrics


def verify_recipe_closure(table, branches, case, conflicts):
    """Independent CNF/RUP check of recipe closure; no packed-mask pruning."""
    from pysat.solvers import Solver
    rows = case['rows']; next_var = rows + 1; clauses = [[-1]]
    for branch, allowed in zip(branches, table['options']):
        variables = list(range(next_var, next_var + len(allowed))); next_var += len(allowed)
        clauses.append(variables)
        clauses += [[-a, -b] for i, a in enumerate(variables) for b in variables[i + 1:]]
        for variable, option in zip(variables, allowed):
            for row, value in zip(branch['full_parent_row_indices'], option['choices']):
                clauses.append([-variable, row + 1 if value else -(row + 1)])
    clauses += [reject_clause(entry['proof'], case) for entry in conflicts]
    with Solver(name='g4', bootstrap_with=clauses, with_proof=True) as solver:
        solver.conf_budget(100000)
        status = solver.solve_limited()
        if status is False:
            lines = solver.get_proof() or []
            return dict(status='exact_recipe_CNF_UNSAT', clauses=clauses, RUP_lines=lines,
                        replay=verify_rup_proof(clauses, lines))
        return dict(status='recipe_CNF_SAT' if status else 'recipe_CNF_budget_unknown')


def run(screen_path, seed_path, output, seconds=90):
    import gurobipy as gp
    if output.exists():
        raise ValueError('fresh immutable branch-join report required')
    screen = json.loads(screen_path.read_bytes()); replay_branches(screen)
    source = screen['source_parent']; case, projected, hints = make_case(source)
    if case['parents'].tolist() != screen['full_parents'] or case['labels'].tolist() != screen['full_labels']:
        raise ValueError('branch recipe source-parent domain changed')
    actual_pattern = np.column_stack(hints[1:4]) @ np.asarray([1, 2, 4])
    if actual_pattern.tolist() != screen['retired_teacher_patterns']:
        raise ValueError('retired source-state truth patterns changed')
    _, F, rhs, digest = context(case['parents'], case['labels']); rows = case['rows']
    seed = json.loads(seed_path.read_bytes())
    if seed['parent_fingerprint'] != inverse_leaf_fingerprint(source) or seed['functional_search']['context_sha256'] != digest:
        raise ValueError('universal conflict seed belongs to another source cell')
    table = pack_recipes(screen['branches'], rows)
    alive = np.ones(table['count'], dtype=bool); affine = affine_phase_rules(table, screen['branches']) if table['count'] else {}
    report = dict(status='finite_branch_recipe_join_in_progress', source_screen=screen_path.as_posix(),
        universal_seed=seed_path.as_posix(), parent_fingerprint=inverse_leaf_fingerprint(source),
        verified_candidate_parent_portfolio=[source], context_sha256=digest,
        recipe_count=table['count'], packed_table_bytes=table['packed'].nbytes,
        affine_phase_rule_candidates=len(affine), exact_conflicts=[], iterations=[], numeric_unresolved_indices=[],
        classifier_conflicts_imported=0, public_catalog_mutated=False, uniform_linear_recurrence_proved=False,
        records=[dict(candidate=None)])
    started = time.monotonic(); deadline = started + seconds
    for proof in seed['functional_search']['exact_Farkas_conflicts']:
        verify_farkas_conflict(F, rhs, F, proof, maximum_bigint_features=256)
        removed = reject_matching_choices(table, alive, proof['zero_rows'], case['labels'])
        report['exact_conflicts'].append(dict(proof=proof, removed=removed, origin='reused_universal_QUBO_conflict'))
    report['survivors_after_exact_seed'] = int(alive.sum()); atomic_json(output, report)
    point = None; functional = None; chosen_index = None
    with gp.Env(params={'OutputFlag': 0, 'ThreadLimit': 1}) as env:
        with gp.Model('join_low_unit_carry_recipes', env=env) as model:
            model.Params.Threads = 1; model.Params.Method = 1; model.Params.SoftMemLimit = 1
            model.Params.FeasibilityTol = 1e-9; model.Params.InfUnbdInfo = 1; model.Params.DualReductions = 0
            q = model.addMVar(F.shape[1], lb=-gp.GRB.INFINITY)
            gap = model.addMConstr(F.astype(float), q, gp.GRB.GREATER_EQUAL, rhs.astype(float))
            selected = case['labels'] * rows + np.arange(rows)
            zero = model.addMConstr(F[selected].astype(float), q, gp.GRB.EQUAL, np.zeros(rows))
            model.setObjective(0); model.update(); equations = zero.tolist(); variables = q.tolist()
            priority = iter(sorted(affine, key=lambda i: (sum(bool(v) for v in affine[i]), affine[i])))
            for iteration in range(2048):
                if not np.any(alive) or time.monotonic() >= deadline:
                    break
                index = next((i for i in priority if alive[i]), None)
                if index is None:
                    index = int(np.argmax(alive))
                choices = carry_choices(table, index, rows)
                new = (case['labels'] + 2 * choices) * rows + np.arange(rows)
                for i in np.flatnonzero(new != selected):
                    before, after = F[selected[i]], F[new[i]]
                    for j in np.flatnonzero(before != after):
                        model.chgCoeff(equations[i], variables[j], float(after[j]))
                selected = new; model.Params.TimeLimit = min(3, max(.01, deadline - time.monotonic()))
                model.optimize(); item = dict(recipe_index=index, numeric_status=model.Status)
                report['iterations'].append(item)
                if model.Status == gp.GRB.INFEASIBLE:
                    proof = recover_farkas_conflict(F, rhs, F, selected, gap.FarkasDual, zero.FarkasDual,
                        kernel_support_limit=128, kernel_feature_limit=256)
                    if proof is not None:
                        verify_farkas_conflict(F, rhs, F, proof, maximum_bigint_features=256)
                        removed = reject_matching_choices(table, alive, proof['zero_rows'], case['labels'])
                        report['exact_conflicts'].append(dict(proof=proof, removed=removed, origin='new_global_join_LP'))
                        item['exactly_removed_recipes'] = removed
                        if not removed:
                            raise AssertionError('exact conflict did not reject its submitted recipe')
                    else:
                        report['numeric_unresolved_indices'].append(index); alive[index] = False
                elif model.SolCount:
                    functional = normalize_fixed_chart(case, choices, env, values=q.X)
                    if functional.get('status') == 'integer_functional_sat':
                        chosen_index = index; break
                    report['numeric_unresolved_indices'].append(index); alive[index] = False
                else:
                    report['numeric_unresolved_indices'].append(index); alive[index] = False
                if iteration % 16 == 0:
                    report['remaining_recipes'] = int(alive.sum()); atomic_json(output, report)
    if chosen_index is not None:
        q, audit = repair_promised_domain(case, functional['coefficients'], case['domain'], case['raw_width'])
        point = instantiate(projected, q)
        point.update(source_variables=source['variables'], source_variable_count_meaning='shared source before one-state retirement',
            source_coordinate_proposal=dict(source_fingerprint=inverse_leaf_fingerprint(source)),
            conditional_cell_coefficients=q, conditional_cell_audit=audit,
            selected_affine_phase_rule=affine.get(chosen_index), selected_recipe_index=chosen_index)
        scalar, vector = independent_check(point, maximum_variables=22)
        point.update(verification=vector, metrics=metrics(point))
        report['records'][0].update(candidate=point, independent_scalar_audit=scalar)
        report['functional_result'] = functional
    report['remaining_recipes'] = int(alive.sum())
    if point is None and not np.any(alive):
        report['independent_recipe_closure'] = verify_recipe_closure(table, screen['branches'], case, report['exact_conflicts'])
        if report['independent_recipe_closure']['status'] == 'recipe_CNF_SAT' and not report['numeric_unresolved_indices']:
            raise AssertionError('packed closure contradicted by the independent recipe CNF')
    report['seconds'] = time.monotonic() - started
    report['status'] = ('finite_branch_recipe_join_independently_verified' if point is not None else
        ('finite_exact_signed_majority_recipe_grammar_closed' if
            report.get('independent_recipe_closure', {}).get('status') == 'exact_recipe_CNF_UNSAT'
         else 'finite_branch_recipe_join_budget_or_numeric_unknown'))
    atomic_json(output, report)
    print('JOIN', source['modulus'], report['status'], 'recipes', table['count'],
        'seed_survivors', report['survivors_after_exact_seed'], 'remaining', report['remaining_recipes'],
        'LPs', len(report['iterations']), 'candidate', None if point is None else metrics(point), flush=True)
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('screen', 'seed', 'output'):
        p.add_argument('--' + name, type=Path, required=True)
    p.add_argument('--seconds', type=float, default=90)
    p.add_argument('--controls', type=Path)
    a = p.parse_args()
    if a.controls is not None:
        import xml.etree.ElementTree as ET
        suites = list(ET.parse(a.controls).getroot().iter('testsuite'))
        if not suites or any(int(s.get('errors', '0')) or int(s.get('failures', '0')) for s in suites):
            raise ValueError('passing packed-recipe controls required')
    run(a.screen, a.seed, a.output, a.seconds)

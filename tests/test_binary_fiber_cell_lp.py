import copy
import itertools
import numpy as np
import pytest
from compiler.binary_fiber_cell_lp import search, replay, context


def test_parity_three_carry_is_found_without_integer_coefficient_search():
    import gurobipy as gp
    parents = np.asarray(list(itertools.product(range(2), repeat=3)))
    labels = parents.sum(axis=1) % 2
    with gp.Env(params={'OutputFlag': 0, 'ThreadLimit': 1}) as env:
        result = search(parents, labels, env, hints=[parents.sum(axis=1) // 2], seconds=5)
    assert result['status'] == 'integer_promised_domain_cell_found'
    assert replay(result)['integer_promised_domain_positive']
    from compiler.binary_fiber_cell_lp import repair_promised_domain
    case, _, _, _ = context(parents, labels)
    # The generic repair requires raw-word order, unlike arbitrary row-order LPs.
    order = np.argsort(parents @ (1 << np.arange(3)))
    ordered, _, _, _ = context(parents[order], labels[order])
    q, audit = repair_promised_domain(ordered, result['functional_result']['coefficients'],
        [0] * len(result['functional_result']['coefficients']), 3)
    assert audit['covered_parent_rows'] == 8 and audit['parent_domain_weight'] == 0
    changed = copy.deepcopy(result)
    changed['functional_result']['coefficients'] = list(changed['functional_result']['coefficients'])
    changed['functional_result']['coefficients'][0] += 1
    with pytest.raises(ValueError):
        replay(changed)
    changed = copy.deepcopy(result); changed['base_clauses'].append([1])
    with pytest.raises(ValueError, match='grammar'):
        replay(changed)
    with gp.Env(params={'OutputFlag': 0, 'ThreadLimit': 1}) as env:
        resumed = search(parents, labels, env, seconds=1, resume=result)
    assert resumed['functional_result'] == result['functional_result']


def test_fixed_zero_auxiliary_control_is_exactly_refuted():
    import gurobipy as gp
    parents = np.asarray(list(itertools.product(range(2), repeat=3)))
    with gp.Env(params={'OutputFlag': 0, 'ThreadLimit': 1}) as env:
        result = search(parents, parents.sum(axis=1) % 2, env, seconds=5, fixed_choice=[0] * 8)
    assert result['status'] == 'exact_promised_domain_binary_fiber_infeasible'
    assert result['RUP_replay']['independent_RUP_replay']
    assert replay(result)['exact_conflicts'] >= 1


def test_duplicate_parent_rows_are_not_silently_accepted():
    with pytest.raises(ValueError, match='distinct'):
        context([[0, 0], [0, 0]], [0, 1])


def test_nonseparable_zero_sections_are_only_excluded_under_the_WLOG_selector():
    import gurobipy as gp
    from scripts.native_threshold_oracle import ThresholdOracle
    from scripts.search_functional_two_state_parity import check_rows
    from compiler.binary_fiber_cell_lp import response_classes
    from compiler.fiber_threshold_classes import verify_classifier_conflict
    parents = np.asarray(list(itertools.product(range(2), repeat=2)))
    case, _, _, _ = context(parents, np.zeros(4, dtype=int))
    classes, selectors = response_classes(case)
    choices = parents.sum(axis=1) % 2
    q = [0, 0, 1, 0] + [0] * 7  # E=p, hence BOTH responses are zero when p=0.
    assert check_rows(case, q, choices)
    selected = (2 * choices) * 4 + np.arange(4)
    with gp.Env(params={'OutputFlag': 0, 'ThreadLimit': 1}) as env:
        import time
        with ThresholdOracle(env, classes, selectors) as oracle:
            result = oracle.check(0, selected, time.monotonic() + 3)
    assert result['conflict'] is not None
    assert verify_classifier_conflict(classes, result['conflict'], selectors)
    assert result['conflict']['valid_only_in_strict_response_selector_grammar']


def test_large_exact_cell_ray_needs_explicit_feature_budget_and_checks_every_column():
    from scripts.search_dyadic_sat_lp_any import verify_farkas_conflict, recover_support_kernel_conflict
    F = np.ones((2, 191), dtype=np.int64); rhs = np.asarray([1, 0])
    proof = dict(gap_rows=[0], gap_weights=[2**70], zero_rows=[1], zero_weights=[-(2**70)])
    with pytest.raises(ValueError, match='big-integer'):
        verify_farkas_conflict(F, rhs, F, proof)
    assert verify_farkas_conflict(F, rhs, F, proof, maximum_bigint_features=256) == 2**70
    bad = F.copy(); bad[1, -1] = 0
    with pytest.raises(ValueError, match='not exactly zero'):
        verify_farkas_conflict(bad, rhs, bad, proof, maximum_bigint_features=256)
    recovered = recover_support_kernel_conflict(F, rhs, F, np.asarray([1]), np.asarray([0, 2]),
        maximum_features=256)
    assert recovered is not None and recovered['strict_integer_contradiction'] > 0

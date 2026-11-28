import copy
import time

import gurobipy as gp
import numpy as np
import pytest

from compiler.fiber_response_preferences import (
    compile_preferences, comparison_rows, score_features, verify_preference_conflict)
from scripts.native_threshold_oracle import PreferenceOracle
from scripts.probe_small_chart_cube_sat_lp import run, replay


def test_shared_quadratic_preference_farkas_rejects_xor_but_not_all_zero_words():
    grammar = compile_preferences([[i, i + 4] for i in range(4)], 3)
    selectors = {i: i + 1 for i in range(8)}
    with gp.Env(params={'OutputFlag': 0, 'ThreadLimit': 1}) as env:
        with PreferenceOracle(env, grammar, selectors) as oracle:
            failed = oracle.check([0, 5, 6, 3], time.monotonic() + 2)
            assert failed['exact_separator'] is None
            assert verify_preference_conflict(grammar, failed['conflict'], selectors)
            changed = copy.deepcopy(failed['conflict'])
            changed['positive_integer_weights'][0] += 1
            with pytest.raises(ValueError, match='exactly zero'):
                verify_preference_conflict(grammar, changed, selectors)
            good = oracle.check([0, 1, 2, 7], time.monotonic() + 2)
            assert good['exact_separator'] is not None
            assert good['conflict'] is None
            failed_again = oracle.check([0, 5, 6, 3], time.monotonic() + 2)
            assert verify_preference_conflict(grammar, failed_again['conflict'], selectors)
    # The all-zero Q has all eight words as zeros. Only the selected XOR
    # labeling is excluded, NOT this valid Q or its full zero set.
    assert grammar['NOT_a_claim_that_all_zero_sections_admit_strict_preferences']


def test_linear_tie_break_preserves_minimum_Q_and_realizes_every_fiber_choice():
    n = 6
    groups = [[context + (state << 3) for state in (0, 1, 3, 7)] for context in range(8)]
    grammar = compile_preferences(groups, n)
    rng = np.random.default_rng(20261028)
    terms = [[i] for i in range(n)] + [[i, j] for i in range(n) for j in range(i + 1, n)]
    full = dict(variables=n, score_terms=terms)
    for _ in range(32):
        coefficients = rng.integers(-3, 4, size=len(terms))
        energies = score_features(full, list(range(1 << n))) @ coefficients
        chosen = [min(group, key=lambda word: (int(energies[word]), word)) for group in groups]
        lookup = {tuple(term): int(value) for term, value in zip(terms, coefficients)}
        response = np.asarray([(1 << n) * lookup[tuple(term)] + ((1 << term[0]) if len(term) == 1 else 0)
                               for term in grammar['score_terms']], dtype=np.int64)
        A, _ = comparison_rows(grammar, chosen)
        assert np.min(A @ response) >= 1
        assert all(energies[word] == min(energies[group]) for word, group in zip(chosen, groups))


def test_four_way_native_fibers_pass_response_filter_and_integer_replay(tmp_path):
    chart = dict(modulus=8, target=1, variables=4, auxiliary_bits=0,
                 left_offset=1, right_offset=1,
                 left_weights=[2, 4, 4, 4], right_weights=[2, 4, 4, 4])
    result = run(chart, tmp_path / 'four_way.json', seconds=2, maximum_cuts=0,
                 use_quadratic_preferences=True)
    assert replay(result)['complete_positive_verified']
    assert result['preference_checks'] >= 1
    assert {len(group) for group in result['quadratic_preference_grammar']['groups']} == {4}
    changed = copy.deepcopy(result)
    changed['quadratic_preference_grammar']['score_terms'].pop()
    with pytest.raises(ValueError, match='grammar changed'):
        replay(changed)


def test_quadratic_preference_grammar_validates_fibers_and_ignores_unchanged_terms():
    grammar = compile_preferences([[0, 4], [1, 5]], 3)
    assert grammar['changed_axes'] == [2]
    assert grammar['score_terms'] == [[2], [0, 2], [1, 2]]
    with pytest.raises(ValueError, match='disjoint'):
        compile_preferences([[0, 4], [4, 5]], 3)
    with pytest.raises(ValueError, match='preferred word'):
        comparison_rows(grammar, [0, 6])


def test_large_matrix_preference_handle_survives_repeated_row_replacement():
    groups = [[context + (state << 9) for state in range(4)] for context in range(512)]
    grammar = compile_preferences(groups, 11)
    selectors = {word: word + 1 for group in groups for word in group}
    with gp.Env(params={'OutputFlag': 0, 'ThreadLimit': 1}) as env:
        with PreferenceOracle(env, grammar, selectors) as oracle:
            good = oracle.check([group[0] for group in groups], time.monotonic() + 2)
            assert good['exact_separator'] is not None
            for _ in range(3):
                chosen = [group[((context & 1) ^ ((context >> 1) & 1))]
                          for context, group in enumerate(groups)]
                failed = oracle.check(chosen, time.monotonic() + 2)
                assert verify_preference_conflict(grammar, failed['conflict'], selectors)

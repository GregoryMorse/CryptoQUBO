from itertools import product
import numpy as np
import pytest
from compiler.integer_count_range import prepare, verify
from compiler.binary_minor_count_range import from_bits
from compiler.lazy_binary_minor_range import solve, subset_cnf


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def test_lazy_range_matches_every_small_parity_and_all_full_care_values():
    p = prepare(cube(3))
    for parity in product((0, 1), repeat=3):
        feasible = any(from_bits(p, parity, bits) is not None for bits in product((0, 1), repeat=4))
        result = solve(p, parity, seconds=2)
        assert (result['form'] is not None) == feasible
        if feasible:
            assert verify(p, parity, tuple(result['form']))
        else:
            assert result['independent_RUP']['empty_clause_verified']


def test_lazy_five_independent_odds_has_an_independent_subset_exclusion():
    p = prepare(cube(5))
    result = solve(p, (1,)*5, seconds=3)
    assert result['status'] == 'exact_THIS_parity_count_range_excluded'
    assert result['independent_RUP']['empty_clause_verified']
    assert result['exclusion_uses_only_source_verified_range_rows']
    from scripts.certify_affine_root_enumeration import replay_rup
    clauses, variables = subset_cnf(p, (1,)*5, result['encoded_row_indices_in_order'])
    assert variables == result['CNF_variables'] and len(clauses) == result['CNF_clauses']
    assert replay_rup(clauses, result['proof_lines'], variables)['empty_clause_verified']


def test_saved_subset_cannot_reference_duplicates_or_outside_rows():
    p = prepare(cube(3))
    for rows in ([0, 0], [-1], [8], [True]):
        with pytest.raises(ValueError, match='range-row indices'):
            subset_cnf(p, (1, 1, 1), rows)


def test_lazy_nonunimodular_model_is_not_relaxed():
    B = np.asarray([[0, 0, 0], [1, 1, 0], [1, 0, 1], [0, 1, 1]], dtype=np.int64)
    with pytest.raises(ValueError, match='unimodular'):
        solve(prepare(B), (1, 1, 1))


def test_count_label_enumeration_never_calls_exhaustion_plain_infeasibility():
    from itertools import product
    from scripts.certify_affine_root_enumeration import replay_rup
    p = prepare(cube(3))
    parity = (1, 1, 1)
    expected = {bits for bits in product((0, 1), repeat=4) if from_bits(p, parity, bits) is not None}
    excluded = []
    for _ in range(17):
        result = solve(p, parity, seconds=2, excluded_minor_words=excluded)
        if result['form'] is None:
            assert result['status'] == 'exact_remaining_minor_count_labels_exhausted'
            clauses, variables = subset_cnf(p, parity, result['encoded_row_indices_in_order'],
                                           excluded_minor_words=excluded)
            assert replay_rup(clauses, result['proof_lines'], variables)['empty_clause_verified']
            break
        word = tuple(result['minor_high_bits'])
        assert word in expected and word not in excluded
        excluded.append(word)
    else:
        raise AssertionError('bounded exact four-bit enumeration did not finish')
    assert set(excluded) == expected

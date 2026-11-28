import itertools
import numpy as np
import pytest
from compiler.one_carry_response_band import response_gap, verify_band, search


def test_response_gap_median_identity_and_carry_complement():
    for b, c, d in itertools.product(range(-4, 5), repeat=3):
        direct = min(b, b + c + d) - min(0, c)
        assert response_gap(b, c, d) == direct
        assert response_gap(b + d, -c, -d) == direct
        if d >= 0:
            assert direct == sorted((b, b - c, b + d))[1]


def test_exact_response_witness_is_necessary_not_a_common_potential_certificate():
    parents = np.asarray(list(itertools.product(range(2), repeat=3)))
    labels = parents.sum(axis=1) % 2; carry = parents.sum(axis=1) // 2
    # (sum(x)-p-2c)^2 has B=1-2*sum(x), C=4-4*sum(x), D=4.
    q = [1, -2, -2, -2, 4, -4, -4, -4, 4]
    assert verify_band(parents, labels, carry, q)['common_quadratic_input_potential_NOT_proved']
    q[-1] = 0
    with pytest.raises(ValueError, match='exact inequality'):
        verify_band(parents, labels, carry, q)


def test_band_master_closes_full_xor_three_QUBO():
    import gurobipy as gp
    from compiler.binary_fiber_cell_lp import context
    from scripts.search_functional_two_state_parity import check_rows
    parents = np.asarray(list(itertools.product(range(2), repeat=3)))
    labels = parents.sum(axis=1) % 2
    with gp.Env(params={'OutputFlag': 0, 'ThreadLimit': 1}) as env:
        result = search(parents, labels, env, seconds=10, maximum_candidates=16)
    assert result['status'] == 'integer_promised_domain_cell_found'
    case, _, _, _ = context(parents, labels)
    found = result['functional_result']
    assert check_rows(case, found['coefficients'], found['selection'])
    assert result['affine_response_parameters'] < result['full_quadratic_parameters']


def test_xor_pair_response_inequalities_match_direct_energy_comparisons():
    from compiler.one_carry_response_band import band_rows
    parents = [[0]]
    for f, choice, b, c, d in itertools.product(range(2), range(2), range(-3, 4), range(-3, 4), range(-3, 4)):
        matrix, bounds = band_rows(parents, [f], [choice], 'xor')
        row_values = matrix @ np.asarray([b, 0, c, 0, d])
        p = f ^ choice; correct = p * b + choice * c + p * choice * d
        expected = [((f ^ (1 - choice)) * b + (1 - choice) * c
            + (f ^ (1 - choice)) * (1 - choice) * d) - correct]
        expected += [(1 - f ^ k) * b + k * c + (1 - f ^ k) * k * d - correct for k in (0, 1)]
        assert list(row_values) == expected
        assert list(bounds) == [choice, 1, 1]


def test_xor_response_rule_is_bound_to_its_exact_QUBO_conflict_context():
    from compiler.binary_fiber_cell_lp import context, reject_clause
    parents = [[0], [1]]; labels = [0, 1]
    first = context(parents, labels); xor = context(parents, labels, 'xor')
    assert first[3] != xor[3]
    assert reject_clause({'zero_rows': [6, 5]}, xor[0]) == [-1, -2]
    with pytest.raises(ValueError, match='arithmetic output'):
        reject_clause({'zero_rows': [6]}, first[0])


def test_exact_band_positive_can_still_fail_the_full_quadratic_potential():
    import gurobipy as gp
    from compiler.binary_fiber_cell_lp import search as full_search, replay
    parents = np.asarray(list(itertools.product(range(2), repeat=3)))
    carry = (parents.sum(axis=1) == 3).astype(int); labels = 1 - carry
    witness = [-1, 0, 0, 0, 4, -2, -2, -2, 4]
    assert verify_band(parents, labels, carry, witness)['exact_integer_response_band']
    # This particular carry duplicates NOT(output); it does not supply the
    # missing nonquadratic common potential for a three-input NAND.
    with gp.Env(params={'OutputFlag': 0, 'ThreadLimit': 1}) as env:
        result = full_search(parents, labels, env, seconds=5, fixed_choice=carry.tolist())
    assert result['status'] == 'exact_promised_domain_binary_fiber_infeasible'
    assert replay(result)['exact_conflicts'] >= 1

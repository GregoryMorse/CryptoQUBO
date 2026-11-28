import numpy as np

from scripts.probe_compact_square_radices import square_table
from scripts.search_square_energy_descent import (lower_energy_chart, objective_row,
    repair_candidate_rows, objective_constraint_rows, coverage_weights)


def test_log_sum_weights_remain_positive_and_prioritize_already_low_energy_fibers():
    weights = coverage_weights([0, 1, 3])
    assert np.all(weights > 0) and weights[0] > weights[1] > weights[2]
    import pytest
    for minima,epsilon in (([-1],0.05),([float('nan')],0.05),([0],0)):
        with pytest.raises(ValueError,match='nonnegative'):
            coverage_weights(minima,epsilon)


def test_lazy_unbounded_objective_retains_all_selected_valid_row_bounds():
    margins = np.array([0, 1, 0, 0])
    assert objective_constraint_rows([0, 2, 2, 3], margins, {0}) == (2, 3)
    assert objective_constraint_rows([0, 2], margins, {0, 2}) == ()


def test_lazy_objective_rejects_invalid_or_out_of_range_representatives():
    import pytest
    margins = np.array([0, 1, 0])
    for rows in ([1], [-1], [3]):
        with pytest.raises(ValueError, match='semantically valid'):
            objective_constraint_rows(rows, margins, set())


def test_constant_one_is_a_feasible_square_descent_start():
    _bits, matrix, margins, groups = square_table(5, (1, 2, 2), (1, 4))
    q = np.zeros(matrix.shape[1], dtype=np.int64)
    q[-1] = 1
    energy = matrix @ q
    assert np.all(energy >= margins)
    selected = lower_energy_chart(groups, energy)
    assert objective_row(matrix, selected) @ q == 5


def test_fiber_update_cannot_increase_selected_energy():
    _bits, matrix, _margins, groups = square_table(5, (1, 2, 2), (1, 4))
    energy = matrix @ np.arange(matrix.shape[1], dtype=np.int64)
    original = tuple(int(group[-1]) for group in groups)
    updated = lower_energy_chart(groups, energy)
    assert sum(energy[list(updated)]) <= sum(energy[list(original)])


def test_weighted_zero_objective_still_covers_every_semantic():
    _bits, matrix, _margins, groups = square_table(5, (1, 2, 2), (1, 4))
    selected = tuple(int(group[0]) for group in groups)
    weights = np.array([0.1, 1, 4, 8, 16])
    q = np.arange(matrix.shape[1], dtype=np.int64)
    assert np.isclose(objective_row(matrix, selected, weights) @ q,
                      weights @ (matrix[list(selected)] @ q))


def test_repair_keeps_all_existing_zeros_and_reopens_missing_fibers():
    groups = (np.array([0, 1, 2]), np.array([3, 4]), np.array([5, 6]))
    energies = np.array([0., 0., 2., 1., 3., 0., 5.])
    candidates = repair_candidate_rows(groups, energies)
    assert [list(group) for group in candidates] == [[0, 1], [3, 4], [5]]
    candidates = repair_candidate_rows(groups, energies, released=(2,))
    assert list(candidates[2]) == [5, 6]


def test_nonzero_repair_never_reports_a_partial_point_as_sat():
    import pytest
    pytest.importorskip('gurobipy')
    from scripts.search_square_energy_descent import repair_point
    from sat_qubo.modular_qubo import ExistentialModularSquareProblem, verify_existential_modular_multiplication_qubo
    # Q=1+x+y-3xy separates the copy relation but misses only its zero input.
    point = {'continuous_coefficients': [1,1,-3,1],
             'selected_words': [0,3], 'fiber_minima': [1,0]}
    certificate, diagnostic = repair_point(2, (1,), (1,), point, omit_zero_fiber=True)
    assert diagnostic['status'] == 'sat'
    assert certificate['auxiliary_bits'] == 1
    problem = ExistentialModularSquareProblem(2, (1,), (1,))
    verified, message, witnesses = verify_existential_modular_multiplication_qubo(
        problem, certificate['coefficients'], 1, tolerance=0)
    assert verified, message
    assert len(witnesses) == 2

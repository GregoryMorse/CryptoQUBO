import numpy as np
import pytest
from compiler.lattice_mass_dual import construct, verify, integer_bounds


def test_mass_search_and_audit_modules_import():
    from scripts.solve_short_lattice_mass import run
    from scripts.audit_short_lattice_mass import run as audit
    from scripts.solve_dual_pruned_lattice_core import run as pruned
    assert callable(run) and callable(audit) and callable(pruned)


def test_exact_l1_mass_bound_and_modified_certificate_rejection():
    A = np.array([[1, 1], [-1, 0]])
    s = np.array([-3, 8])
    proof = construct(A, s, [1, 0])
    assert verify(A, s, proof)['integer_move_mass_lower_bound'] == 3
    bad = dict(proof, objective_numerator=4)
    with pytest.raises(ValueError):
        verify(A, s, bad)


def test_normalization_makes_rounded_dual_feasible_even_with_negative_entries():
    A = np.array([[3, -7], [-2, 5]])
    proof = construct(A, np.array([-2, 0]), [.25, 0], scale=100)
    assert verify(A, np.array([-2, 0]), proof)['rational_lower_bound'] == [2, 7]
    with pytest.raises(ValueError):
        construct(A, [0, 0], [-1, 0])


def test_reduced_cost_fixing_and_covers_preserve_all_bounded_integer_points():
    import itertools
    A = np.array([[2, -1, 3]])
    slack = np.array([-4])
    proof = construct(A, slack, [1 / 3])
    for limit in (2, 3):
        pruning = integer_bounds(A, slack, proof, limit)
        image = np.c_[A, -A]
        for values in itertools.product(range(limit + 1), repeat=6):
            y = np.asarray(values)
            if y.sum() > limit or np.any(image @ y + slack < 0):
                continue
            assert np.all(y <= pruning['variable_upper_bounds'])
            assert sum(int(a) * b for a, b in zip(y, pruning['reduced_cost_numerators'])) <= pruning['residual_budget']
            for cover in pruning['cover_cuts']:
                assert y[cover['indices']].sum() <= cover['upper']

import numpy as np
import pytest
from compiler.count_retirement_geometry import prepare, affine_dependency, replay
from compiler.binary_minor_count_range import solve
from compiler.integer_count_range import prepare as range_problem
from scripts.probe_quaternary_affine_carry_cell import geometry_master


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def test_duplicate_count_parity_is_dropped_without_a_new_state():
    B = cube(3)
    g = prepare(B, [[0, 1, 1, 0], [0, 1, 1, 0], [0, 1, 0, 1]])
    assert affine_dependency(g) == [0, 1]
    assert replay(g, [0, 1]) == [0]*4


def test_three_products_retire_to_one_majority_count_with_full_replay():
    Solver = pytest.importorskip('pysat.solvers').Solver
    B = cube(3)
    g = prepare(B, [[0, 1, 1, 0], [0, 1, 0, 1], [0, 0, 1, 1]])
    assert affine_dependency(g) is None
    clauses, _ = geometry_master(g['quadratic'], g['old'], 3)
    with Solver(name='m22', bootstrap_with=clauses) as solver:
        assert solver.solve()
        model = {abs(v): int(v > 0) for v in solver.get_model()}
    mask = tuple(model[i+1] for i in range(3))
    selected = [i for i in range(3) if model[4+i]]
    assert mask == (1, 1, 1) and selected == [0, 1, 2]
    result = solve(range_problem(B), mask, seconds=3)
    assert result['form'] is not None
    delta = replay(g, selected, result['form'])
    old = sum(g['values'][j]//2 for j in selected) % 2
    new = g['A']@np.asarray(result['form'])//2
    assert np.array_equal(old ^ new, (g['A']@np.asarray(delta)) % 2)


def test_false_or_out_of_range_retirements_are_rejected():
    B = cube(3)
    g = prepare(B, [[0, 1, 1, 0], [0, 1, 0, 1]])
    with pytest.raises(ValueError, match='not an affine parity identity'):
        replay(g, [0])
    with pytest.raises(ValueError, match='outside0..3'):
        replay(g, [0, 1], [0, 4, 0, 0])

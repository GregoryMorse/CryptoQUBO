from itertools import combinations
import pytest
from compiler.target_count_template_geometry import problem
from scripts.probe_quaternary_affine_carry_cell import geometry_master


def test_original_oversized_default_retirement_is_a_false_CNF_not_an_error():
    clauses, _ = geometry_master([1], [1], 2, outputs=2)
    assert [] in clauses


def test_one_fresh_count_is_allowed_without_any_known_template():
    Solver = pytest.importorskip('pysat.solvers').Solver
    q = [1, 2, 4]
    clauses, _, selectors = problem(q, 1, [], 3, maximum_known=0)
    with Solver(name='m22', bootstrap_with=clauses) as solver:
        assert solver.solve()
        model = {abs(v): int(v > 0) for v in solver.get_model()}
    assert not selectors and [model[i+1] for i in range(3)] == [1, 1, 0]


def test_fresh_count_reuses_known_product_and_respects_gate_budget():
    Solver = pytest.importorskip('pysat.solvers').Solver
    pairs = list(combinations(range(4), 2))
    q = [1 << j for j in range(6)]
    first = q[pairs.index((0, 1))]
    second = q[pairs.index((2, 3))]
    clauses, _, selectors = problem(q, first ^ second, [first], 4, maximum_known=1)
    with Solver(name='m22', bootstrap_with=clauses) as solver:
        assert solver.solve()
        model = {abs(v): int(v > 0) for v in solver.get_model()}
    assert model[selectors[0]] == 1
    assert [model[i+1] for i in range(4)] == [0, 0, 1, 1]
    clauses, _, _ = problem(q, first ^ second, [first], 4, maximum_known=0)
    with Solver(name='m22', bootstrap_with=clauses) as solver:
        assert not solver.solve()

from itertools import combinations
import numpy as np
import pytest
from compiler.integer_count_range import prepare, verify, fit
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.probe_quaternary_affine_carry_cell import geometry_master


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def test_exact_minor_range_representation_and_signed_forms():
    p = prepare(cube(3))
    assert verify(p, (1, 1, 1), (0, 1, 1, 1))
    assert verify(p, (1, 1, 1), (3, -1, -1, -1))
    assert not verify(p, (1, 1, 1), (1, 1, 1, 1))
    assert not verify(p, (0, 1, 1), (0, 1, 1, 1))


def test_nonunimodular_minor_retains_integer_divisibility():
    B = np.asarray([[0, 0, 0], [1, 1, 0], [1, 0, 1], [0, 1, 1]], dtype=np.int64)
    p = prepare(B)
    assert p['denominator'] == 2
    assert np.array_equal(p['numerator']@p['A'][p['minor_rows']], 2*np.eye(4, dtype=np.int64))
    assert verify(p, (1, 1, 1), (0, 1, 1, 1))


def test_streaming_minor_does_not_miss_the_free_high_orbit_bit():
    p = prepare(cube(13))
    assert len(p['minor_rows']) == 14 and max(p['minor_rows']) >= 4096
    assert p['denominator'] == 1


def test_default_fitter_uses_strong_LP_before_integer_wrap_variables():
    # No Gurobi import or environment is needed when the strong first-stage
    # LP/SAT already recovers a valid count.
    pytest.importorskip('pysat.solvers')
    p = prepare(cube(3))
    result = fit(p, (1, 1, 1), None, seconds=2)
    assert result['binary_minor_fast_path'] and result['form'] is not None
    assert verify(p, (1, 1, 1), tuple(result['form']))


def test_default_fitter_recovers_after_an_eager_encoding_timeout(monkeypatch):
    pytest.importorskip('pysat.solvers')
    import compiler.binary_minor_count_range as eager
    monkeypatch.setattr(eager, 'solve', lambda *args, **kwargs: dict(
        status='binary_minor_encoding_time_budget_NOT_infeasibility', form=None))
    p = prepare(cube(3))
    result = fit(p, (1, 1, 1), None, seconds=2)
    assert result['binary_minor_lazy_fallback'] and result['form'] is not None
    assert verify(p, (1, 1, 1), tuple(result['form']))


def test_two_independent_cliques_recover_four_product_control():
    Solver = pytest.importorskip('pysat.solvers').Solver
    B = cube(4)
    span = BinarySpan(((1 << len(B))-1, *(bit_column(B[:, i]) for i in range(4))))
    pairs = list(combinations(range(4), 2))
    q = [span.reduce(bit_column(B[:, i] & B[:, j]))[0] for i, j in pairs]
    old = [q[pairs.index(pair)] for pair in ((0, 1), (0, 2), (1, 2), (2, 3))]
    clauses, _ = geometry_master(q, old, 4, outputs=2, fix_all=True)
    with Solver(name='g4', bootstrap_with=clauses) as solver:
        assert solver.solve()
        model = {abs(v): int(v > 0) for v in solver.get_model()}
    masks = [[model[out*4+i+1] for i in range(4)] for out in range(2)]
    target = B[:, 0]*B[:, 1] ^ B[:, 0]*B[:, 2] ^ B[:, 1]*B[:, 2] ^ B[:, 2]*B[:, 3]
    value = np.zeros(len(B), dtype=np.int64)
    for mask in masks:
        S = B@np.asarray(mask)
        value ^= (S*(S-1)//2) % 2
    assert np.array_equal(value, target)


def test_minor_value_solver_recovers_known_counter_if_licensed():
    gp = pytest.importorskip('gurobipy')
    try:
        env = gp.Env(empty=True)
        env.setParam('OutputFlag', 0)
        env.start()
    except gp.GurobiError as error:
        pytest.skip('licensed Gurobi unavailable: '+str(error))
    p = prepare(cube(3))
    with env:
        result = fit(p, (1, 1, 1), env, seconds=2)
    assert result['form'] is not None and verify(p, (1, 1, 1), tuple(result['form']))


def test_nonunimodular_integer_solver_keeps_divisibility_if_licensed():
    gp = pytest.importorskip('gurobipy')
    try:
        env = gp.Env(empty=True)
        env.setParam('OutputFlag', 0)
        env.start()
    except gp.GurobiError as error:
        pytest.skip('licensed Gurobi unavailable: '+str(error))
    B = np.asarray([[0, 0, 0], [1, 1, 0], [1, 0, 1], [0, 1, 1]], dtype=np.int64)
    p = prepare(B)
    with env:
        result = fit(p, (1, 1, 1), env, seconds=2)
    assert result['form'] is not None and verify(p, (1, 1, 1), tuple(result['form']))

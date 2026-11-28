from itertools import product
import os
import time
import numpy as np
import pytest
from scripts.search_trace_relation_window import (
    copied_norm_map, lifted512_case, replicated_product_case, assert_counted_geometry,
)
from scripts.compile_sector_trace_mobius_leaf import class_problem, compile_leaf
from scripts.search_free_orbit_fiber_rechart import copied_quality
from sat_qubo.sector_trace_inverse import RELATION_CELL


def test_counted_norm_map_matches_actual_known512_copy_and_offset_cost():
    parent = class_problem(9, folded_high=True)
    for gauge in (0, 119, 255, 42):
        assert_counted_geometry(parent, gauge)
        T, shift = copied_norm_map(8, 4, gauge)
        leaf = compile_leaf(parent, gauge, class_q=RELATION_CELL)
        assert max(2, max(abs(T @ np.asarray(RELATION_CELL)+shift))) == copied_quality(leaf)[1]


def test_counted_norm_is_coefficientwise_exact_for_arbitrary_polynomials():
    rng = np.random.default_rng(372)
    parent = class_problem(10, folded_high=True)
    g = len(parent['masks']); k = parent['k']
    for _ in range(12):
        q = tuple(map(int, rng.integers(-5, 6, g*(g+1)//2+1)))
        gauge = int(rng.integers(1 << g))
        assert_counted_geometry(parent, gauge)
        T, shift = copied_norm_map(g, k, gauge)
        assert max(2, max(abs(T @ np.asarray(q)+shift))) == copied_quality(compile_leaf(parent, gauge, class_q=q))[1]


def test_parent_lift_top_state_is_conditional_majority_not_an_extra_monomial():
    case = lifted512_case()
    assert case['top_state_ANF'] == [3, 9, 10, 17]
    assert len(case['selected']) == 32
    assert all(row in group for row, group in zip(case['selected'], case['groups']))
    rows = case['bits'][case['selected']]
    for row in rows:
        a, b, c, d, e = map(int, row[:5])
        assert row[-1] == (((a+b+d) >= 2) ^ bool(a*e))


def test_all_small_parent_lift_parameters_preserve_arithmetic_witnesses():
    for weight in product((0, 1), repeat=4):
        for affine in ((0,)*5, (1,)*5, (1, 0, 1, 0, 1)):
            case = lifted512_case(weight, affine)
            assert np.all(case['valid'][case['selected']])
            assert max(mask.bit_count() for mask in case['top_state_ANF']) <= 2


def test_every_replicated_product_is_active_and_has_a_verified_seed():
    for index in range(5, 11):
        case = replicated_product_case(index)
        g = len(case['problem']['masks'])
        assert g == 12
        assert all(0 < w < 1024 for w in case['weight_split'])
        assert all(case['problem']['trace_weights'][i] for i in range(5, g))
        energy = case['integerF'] @ np.asarray(case['known_cell_q'])
        assert np.all(energy >= 0)
        assert np.all(energy[~case['valid']] >= 1)
        assert not np.any(energy[case['selected']])
        assert_counted_geometry(case['problem'], 0)
        assert copied_quality(compile_leaf(case['problem']))[0] == 27


@pytest.mark.skipif(os.environ.get('CRYPTOQUBO_SOLVER_CONTROLS') != '1',
                    reason='explicit bounded server solver control')
def test_seeded_separation_and_integer_polish_reproduce_the_verified1024_cell(monkeypatch):
    gp = pytest.importorskip('gurobipy')
    import scripts.search_trace_relation_window as window
    case = replicated_product_case(5)
    case['force_seeded_master'] = True
    chosen = list(map(int, case['selected']))
    case['selected'] = np.asarray([3055]+[w for w in chosen if w != 3055])
    # Force the integer path; rational recovery must not masquerade as the
    # integer test. The expected solution still needs the whole-cube audit.
    monkeypatch.setattr(window, 'common_denominator_candidates', lambda *a, **k: ())
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        leaf, records, proof = window.solve_window(case, env, time.monotonic()+15,
                                                   maximum_gauges=1, integer_seconds=5)
    assert proof is None and leaf is not None
    assert leaf['COPY_quality'][:2] == (27, 2)
    assert leaf['verification']['complete_cube_assignments'] == 1 << 16
    assert records[0]['stage'] == 'exact_integer_seed_feasibility'
    assert records[-1]['full_cube_relaxation_verified']
    assert 'integer_norm2_status' in records[-1]

from itertools import product
import numpy as np
from compiler.integer_count_range import prepare
from compiler.projected_gray_geometry import solve, subset_cnf
from compiler.gray_count_range import gray, solve as fit_height


def test_eliminating_the_high_digit_is_an_all_integer_identity():
    for R, H in product(range(-30, 31), range(-5, 6)):
        assert int(gray(np.asarray([R+4*H]))[0]) == (int(gray(np.asarray([R]))[0]) ^ (H & 1))


def test_joint_low_digit_geometry_and_separate_height_recover_a_known_cell():
    B = np.asarray([[w >> j & 1 for j in range(3)] for w in range(8)], dtype=np.int64)
    p = prepare(B)
    # One genuine count output,duplicated3times as a solver control ONLY.
    h = ((B.sum(axis=1)//2) & 1)
    old = np.column_stack((h, h, h))
    r = solve(p, old, seconds=3)
    assert r['low_minor'] is not None and len(r['selected']) == 3
    fitted = fit_height(p, h, fixed_low_minor=r['low_minor'], seconds=3)
    assert fitted['form'] is not None
    values = p['A']@np.asarray(fitted['form'])
    assert np.all((0 <= values) & (values <= 7))
    assert not np.any(gray(values) ^ (p['A']@np.asarray(fitted['phase']) % 2) ^ h)


def test_every_tiny_projected_geometry_assignment_matches_the_integer_formula():
    from pysat.solvers import Solver
    B = np.asarray([[0, 0], [1, 0], [0, 1], [1, 1]], dtype=np.int64)
    p = prepare(B)
    h = B[:, 0]*B[:, 1]
    old = np.column_stack((h, h, h))
    clauses, _ = subset_cnf(p, old, list(range(4)))
    with Solver(name='m22', bootstrap_with=clauses) as solver:
        for bits in product((0, 1), repeat=9):
            v = np.asarray([bits[2*j]+2*bits[2*j+1] for j in range(3)])
            selected = np.asarray(bits[6:])
            target = old@selected % 2
            delta = target ^ ((p['C'] % 2)@target[p['minor_rows']] % 2)
            correct = not np.any(gray(p['C']@v) ^ ((p['C'] % 2)@(v//2) % 2) ^ delta)
            expected = v[0] <= 1 and selected.sum() >= 3 and correct
            assert solver.solve(assumptions=[(j+1)*(1 if value else -1) for j, value in enumerate(bits)]) == bool(expected)


def test_continuation_rebuilds_the_exact_source_subset_instead_of_cold_restarting():
    B = np.asarray([[w >> j & 1 for j in range(3)] for w in range(8)], dtype=np.int64)
    p = prepare(B)
    h = B.sum(axis=1)//2
    old = np.column_stack((h, h, h))
    rows = [0, 2, 5]
    clauses, variables = subset_cnf(p, old, rows)
    checkpoint = dict(status='projected_Gray_geometry_budget_NOT_infeasibility',
        complete_care_rows=8, independent_unknowns=11, excluded_low_minors=[],
        encoded_row_indices_in_order=rows, CNF_clauses=len(clauses), CNF_variables=variables)
    r = solve(p, old, seconds=3, resume=checkpoint)
    assert r['low_minor'] is not None
    assert r['initial_source_rows_reused'] == 3 and r['saved_subset_CNF_rebuilt_exactly']
    assert r['encoded_row_indices_in_order'][:3] == rows
    assert not r['CDCL_learned_clauses_restored']

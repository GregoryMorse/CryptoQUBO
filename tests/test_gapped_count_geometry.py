from itertools import product
import numpy as np
from compiler.integer_count_range import prepare
from compiler.gapped_count_geometry import solve, subset_cnf
from compiler.gray_count_range import solve as fit_height
from scripts.certify_affine_root_enumeration import replay_rup


def fixture():
    B = np.asarray([[w >> j & 1 for j in range(3)] for w in range(8)], dtype=np.int64)
    old = np.column_stack((B[:, 0]*B[:, 1], B[:, 0]*B[:, 2], B[:, 1]*B[:, 2]))
    return prepare(B), old


def test_geometry_finds_the_three_edge_majority_and_height_is_separately_checked():
    p, old = fixture()
    r = solve(p, old, 2, seconds=3)
    assert r['remainder_minor'] is not None and len(r['selected']) >= 2
    target = old[:, r['selected']].sum(axis=1) % 2
    h = fit_height(p, target, output_gap=2, fixed_remainder_minor=r['remainder_minor'], seconds=3)
    assert h['form'] is not None
    S = p['A']@np.asarray(h['form'])
    z = target ^ (p['A']@np.asarray(h['phase']) % 2)
    assert set(S-2*z) <= {0, 1}


def test_two_edge_path_is_not_one_clique_and_subset_RUP_rebuilds():
    p, old = fixture()
    old = old[:, :2]
    r = solve(p, old, 2, seconds=3)
    assert r['status'] == 'exact_THIS_gap_ANY2plus_one_root_geometry_excluded'
    clauses, variables = subset_cnf(p, old, 2, r['encoded_row_indices_in_order'])
    assert len(clauses) == r['CNF_clauses'] and variables == r['CNF_variables']
    assert replay_rup(clauses, r['proof_lines'], variables)['empty_clause_verified']


def test_all_tiny_geometry_assignments_match_the_direct_modular_predicate():
    from pysat.solvers import Solver
    p, old = fixture()
    for gap in (2, 3, 4, 5):
        clauses, _ = subset_cnf(p, old, gap, list(range(8)))
        with Solver(name='m22', bootstrap_with=clauses) as solver:
            for bits in product((0, 1), repeat=7):
                b, selected = np.asarray(bits[:4]), np.asarray(bits[4:])
                R = p['C']@b
                target = old@selected % 2
                delta = target ^ (p['C'] % 2)@target[p['minor_rows']] % 2
                remainder = R % (2*gap)
                expected = (not b[0] and selected.sum() >= 2
                    and np.all((remainder == gap*delta) | (remainder == gap*delta+1)))
                assert solver.solve(assumptions=[(j+1)*(1 if v else -1) for j, v in enumerate(bits)]) == bool(expected)

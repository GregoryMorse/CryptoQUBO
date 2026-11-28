from itertools import combinations
import numpy as np
import pytest
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.probe_quaternary_affine_carry_cell import geometry_master


def problem(width, target):
    B = np.asarray([[w >> i & 1 for i in range(width)] for w in range(1 << width)], dtype=np.int64)
    span = BinarySpan(((1 << len(B))-1, *(bit_column(B[:, i]) for i in range(width))))
    quadratic = [span.reduce(bit_column(B[:, i] & B[:, j]))[0] for i, j in combinations(range(width), 2)]
    old = [span.reduce(bit_column(target(B)))[0]]
    return geometry_master(quadratic, old, width, fix_all=True), B


def test_full_five_input_count_has_the_expected_clique():
    Solver = pytest.importorskip('pysat.solvers').Solver
    (clauses, _), B = problem(5, lambda B: (B.sum(axis=1)//2) % 2)
    with Solver(name='g4', bootstrap_with=clauses) as solver:
        assert solver.solve()
        values = {abs(v): int(v > 0) for v in solver.get_model()}
    assert [values[i+1] for i in range(5)] == [1]*5
    assert np.array_equal((B.sum(axis=1)*(B.sum(axis=1)-1)//2) % 2, (B.sum(axis=1)//2) % 2)


def test_cubic_target_is_not_misclassified_as_an_affine_bit1_clique():
    Solver = pytest.importorskip('pysat.solvers').Solver
    (clauses, variables), _ = problem(3, lambda B: B[:, 0] & B[:, 1] & B[:, 2])
    from scripts.certify_affine_root_enumeration import explicit_empty_step, replay_rup
    with Solver(name='g4', bootstrap_with=clauses, with_proof=True) as solver:
        assert not solver.solve()
        checked = replay_rup(clauses, explicit_empty_step(solver.get_proof()), variables)
    assert checked['empty_clause_verified']

import numpy as np
import pytest
from pysat.solvers import Solver
from compiler.new_count_feature_master import Model, solve
from compiler.integer_count_range import prepare
from compiler.current_care_technology import pack


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def test_signed_row_difference_mod4_matches_every_unrestricted_minor_assignment():
    B = cube(3)
    p = prepare(B)
    m = Model(p, B, 0, [[0, 1, 1, 0]], retained=1)
    pairs = [(0, 7), (1, 6), (2, 5)]
    literals = [m.difference(a, b) for a, b in pairs]
    with Solver(name='m22', bootstrap_with=m.cnf.clauses) as solver:
        for word in range(1 << (2*m.d)):
            bits = [(word >> j) & 1 for j in range(2*m.d)]
            if bits[1]:
                continue
            assumptions = [j+1 if v else -j-1 for j, v in enumerate(bits)]
            minor = np.asarray([bits[2*j]+2*bits[2*j+1] for j in range(m.d)], dtype=np.int64)
            S = m.C @ minor
            for (a, b), lit in zip(pairs, literals):
                expected = (int(S[a])-int(S[b])) % 4 != 0
                assert solver.solve(assumptions=[*assumptions, lit if expected else -lit])
                assert not solver.solve(assumptions=[*assumptions, -lit if expected else lit])


def test_exact_height_encoding_rejects_out_of_range_integer_counts():
    B = cube(2)
    m = Model(prepare(B), B, 0, [[0, 1, 1]], retained=1)
    for i in range(len(B)):
        m.add_row(i)
    with Solver(name='m22', bootstrap_with=m.cnf.clauses) as solver:
        for word in range(1 << (2*m.d)):
            bits = [(word >> j) & 1 for j in range(2*m.d)]
            if bits[1]:
                continue
            S = m.C @ np.asarray([bits[2*j]+2*bits[2*j+1] for j in range(m.d)], dtype=np.int64)
            expected = bool(np.all((S >= 0) & (S <= 3)))
            assert solver.solve(assumptions=[j+1 if v else -j-1 for j, v in enumerate(bits)]) == expected


def test_cold_new_count_and_free_phase_teacher_is_recovered_without_seed():
    B = cube(6)
    p = prepare(B)
    forms = [[0, 1, 1, 0, 0, 0, 0], [0, 0, 0, 1, 1, 0, 0]]
    H = (B[:, 0]&B[:, 1])^(B[:, 2]&B[:, 3])^(B[:, 4]&B[:, 5])^B[:, 0]^B[:, 4]
    result = solve(p, B, pack(H), forms, retained=2, seconds=4)
    assert result['point'] is not None
    assert result['point']['full_care_identity_verified']
    assert not result['seed_matching_count']
    assert not result['arbitrary_coefficient_cap_used']


def test_heldout_matching_must_be_a_real_original_coordinate_trade():
    B = cube(3)
    m = Model(prepare(B), B, pack(B[:, 0]&B[:, 1]), [[0, 1, 1, 0]], retained=1)
    with pytest.raises(ValueError, match='annihilate'):
        m.add_matching([0, 1], [[0, 1]])


def test_resume_replays_height_rows_and_original_trades_not_reference_counts():
    B = cube(6)
    p = prepare(B)
    forms = [[0, 1, 1, 0, 0, 0, 0], [0, 0, 0, 1, 1, 0, 0]]
    H = pack((B[:, 0]&B[:, 1])^(B[:, 2]&B[:, 3])^(B[:, 4]&B[:, 5]))
    first = solve(p, B, H, forms, retained=2, seconds=3)
    second = solve(p, B, H, forms, retained=2, seconds=3, resume=first)
    assert second['point'] is not None
    assert second['resumed_height_rows'] == len(first['encoded_height_rows'])
    bad = dict(encoded_height_rows=first['encoded_height_rows'],
        learned_matchings=[dict(rows=[0, 1], pairs=[[0, 1]])])
    with pytest.raises(ValueError, match='annihilate'):
        solve(p, B, H, forms, retained=2, seconds=3, resume=bad)

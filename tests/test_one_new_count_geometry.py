import numpy as np
from compiler.one_new_count_geometry import geometry, solve, complement_taxonomy
from compiler.integer_count_range import prepare
from compiler.current_care_technology import pack


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def test_cold_signature_and_range_recover_the_unknown_counter_with_old_phase():
    B = cube(6)
    old = [[0, 1, 1, 0, 0, 0, 0], [0, 0, 0, 1, 1, 0, 0]]
    H = pack((B[:, 0]&B[:, 1])^(B[:, 2]&B[:, 3])^(B[:, 4]&B[:, 5])^B[:, 0]^B[:, 4])
    r = solve(prepare(B), B, H, old, retained=2, seconds=5)
    assert r['point'] is not None and r['point']['physical_count_outputs'] == 3
    assert r['point']['full_integer_range_and_carry_verified']


def test_cubic_target_is_not_reported_as_a_quadratic_signature():
    B = cube(4)
    r = geometry(B, pack(B[:, 0]&B[:, 1]&B[:, 2]), [[0, 1, 1, 0, 0]], 1)
    assert r['status'] == 'target_outside_quadratic_care_span_NOT_general_QUBO_exclusion'


def test_each_count_high_has_its_integer_coefficient_parity_clique():
    B = cube(4)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    for f in ([0, 1, 1, 1, 0], [2, -1, 0, 1, 0], [1, 2, 0, 0, 0]):
        S = A @ f
        assert np.all((S >= 0) & (S <= 3))
        H = pack(S//2)
        g = geometry(B, H, [[0, 1, 1, 0, 0]], 1)
        q = 0
        for (i, j), col in zip(g['pairs'], g['q']):
            if f[i+1] & f[j+1] & 1:
                q ^= col
        assert q == g['wanted']


def test_global_two_mask_master_recovers_two_new_counts_without_a_guessed_difference():
    B = cube(6)
    old = [[0, 1, 1, 0, 0, 0, 0]]
    H = pack((B[:, 0]&B[:, 1])^(B[:, 2]&B[:, 3])^(B[:, 4]&B[:, 5]))
    r = solve(prepare(B), B, H, old, retained=1, new_outputs=2, seconds=5)
    assert r['point'] is not None and len(r['point']['new_count_forms']) == 2
    assert r['point']['physical_count_outputs'] == 3
    assert r['point']['full_integer_range_and_carry_verified']


def test_global_three_mask_master_recovers_three_new_counts_without_a_guessed_difference():
    B = cube(8)
    old = [[0, 1, 1, 0, 0, 0, 0, 0, 0]]
    H = pack((B[:, 0]&B[:, 1])^(B[:, 2]&B[:, 3])^(B[:, 4]&B[:, 5])^(B[:, 6]&B[:, 7]))
    r = solve(prepare(B), B, H, old, retained=1, new_outputs=3, seconds=5)
    assert r['point'] is not None and len(r['point']['new_count_forms']) == 3
    assert r['point']['physical_count_outputs'] == 4


def test_at_most_bound_includes_cheaper_subsets_and_charges_actual_states():
    B = cube(4)
    old = [[0, 1, 1, 0, 0], [0, 0, 0, 1, 1]]
    H = pack(B[:, 0]&B[:, 1])
    r = solve(prepare(B), B, H, old, retained=2, new_outputs=1, seconds=5, at_most=True)
    assert r['point'] is not None
    assert r['point']['physical_count_outputs'] == len(r['point']['selected_old_indices'])+1
    assert r['point']['physical_count_outputs'] <= 3


def test_complement_taxonomy_covers_every_nondominated_small_three_mask_solution():
    from pysat.solvers import Solver
    B = cube(3)
    H = pack((B.sum(axis=1)//2).astype(np.int64))
    forms = [[0, 1, 1, 1]]
    g = geometry(B, H, forms, 1, new_outputs=3, at_most=True)
    checked = complement_taxonomy(g)
    assert checked['constant_target_delta'] == 1
    branches = set()
    with Solver(name='m22', bootstrap_with=g['cnf'].clauses) as solver:
        for word in range(512):
            if not solver.solve(assumptions=[i+1 if word >> i & 1 else -i-1 for i in range(9)]):
                continue
            masks = [(word >> (3*j)) & 7 for j in range(3)]
            if not all(masks):
                continue
            norms = [m.bit_count() % 2 for m in masks]
            if norms == [1, 1, 1]:
                branches.add('odd')
            else:
                assert norms == [0, 0, 0] and masks[0] ^ masks[1] ^ masks[2] == 0
                branches.add('even_zero_sum')
    assert branches == {'odd', 'even_zero_sum'}

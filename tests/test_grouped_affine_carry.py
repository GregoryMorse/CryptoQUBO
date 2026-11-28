from itertools import product
import numpy as np
import pytest
from compiler.grouped_affine_carry import solve
from compiler.current_care_technology import pack


def cube(n):
    return np.asarray(list(product((0, 1), repeat=n)), dtype=np.int64)


def test_free_phase_resolves_raw_group_ambiguity():
    B = cube(5)
    groups = [(int(s),) for s in B[:, 1:].sum(axis=1)]
    H = B[:, 0] ^ (B[:, 1:].sum(axis=1) >= 2)
    r = solve(B, pack(H), groups)
    assert r['status'].endswith('_SAT') and r['point']['complete_care_identity_verified']
    phase = np.asarray(r['point']['phase'][1:])
    table = {tuple(row['key']): row['value'] for row in r['point']['group_values']}
    assert np.array_equal(((B @ phase) & 1) ^ [table[g] for g in groups], H)


def test_exact_negative_witness_annihilates_coordinates_and_groups():
    B = cube(3)
    H = B[:, 0] & B[:, 1]
    groups = [(int(v),) for v in B[:, 2]]
    r = solve(B, pack(H), groups)
    assert r['status'].endswith('_UNSAT')
    rows = r['witness']['rows']
    assert np.all(B[rows].sum(axis=0) % 2 == 0)
    assert sum(int(H[i]) for i in rows) % 2 == 1
    for g in set(groups):
        assert sum(groups[i] == g for i in rows) % 2 == 0


def test_richer_grouping_reopens_an_excluded_collapse():
    B = cube(3)
    H = B[:, 0] & B[:, 1]
    r = solve(B, pack(H), [(int(s),) for s in B[:, :2].sum(axis=1)])
    assert r['status'].endswith('_SAT')
    assert r['point']['complete_care_identity_verified']
    with pytest.raises(ValueError):
        solve(B, pack(H), [(0,)] * (len(B) - 1))

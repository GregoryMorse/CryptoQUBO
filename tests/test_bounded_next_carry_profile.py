import numpy as np
import pytest
from compiler.bounded_next_carry_profile import quadratic_profile, profile_leaf


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def test_quadratic_majority_carry_is_reconstructed_on_all_rows():
    B = cube(3)
    labels = B.sum(axis=1)//2
    r = quadratic_profile(B, labels)
    assert r['status'] == 'next_carry_in_THIS_quadratic_care_span'
    actual = np.zeros(len(B), dtype=np.int64)
    for monomial in r['Boolean_polynomial_monomials']:
        actual ^= np.prod(B[:, monomial], axis=1) if monomial else 1
    assert np.array_equal(actual, labels)


def test_cubic_carry_has_a_literal_dual_trade_not_a_Sidon_proxy():
    B = cube(3)
    labels = np.prod(B, axis=1)
    r = quadratic_profile(B, labels)
    assert r['status'] == 'next_carry_OUTSIDE_THIS_quadratic_care_span'
    rows = r['dual_row_indices']
    assert len(rows) == 8
    assert sum(labels[rows])%2 == 1
    assert all(sum(B[rows, i])%2 == 0 for i in range(3))
    assert all(sum(B[rows, i]*B[rows, j])%2 == 0 for i in range(3) for j in range(i))


def test_actual_small_unit_chart_is_freshly_audited_without_raising_cube_guards():
    leaf = dict(modulus=8, target=1, variables=2, auxiliary_bits=0, coefficients=[0]*4,
                left_offset=1, right_offset=1, left_weights=[2,4], right_weights=[2,4])
    r = profile_leaf(leaf)
    assert r['status'] == 'next_carry_in_THIS_quadratic_care_span'
    assert r['fresh_typed_proof_replayed'] and r['unique_complete_unit_pairs'] == 4
    assert r['existing_construction_guards_UNCHANGED']


def test_large_or_nonboolean_inputs_fail_closed():
    with pytest.raises(ValueError, match='Boolean'):
        quadratic_profile(np.asarray([[0.5, 0]]), np.asarray([0]))
    with pytest.raises(ValueError, match='bounded'):
        profile_leaf(dict(modulus=65536, target=1, variables=49))

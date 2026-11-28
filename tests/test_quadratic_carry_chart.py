from itertools import product
import random
import numpy as np
from compiler.quadratic_carry_chart import analyze, factor_quadratic, pack, prepare_full_care, find_anchor


def test_cubic_control_has_replayed_quadratic_nonmembership_dual():
    B = np.asarray(list(product(range(2), repeat=3)), dtype=np.int64)
    carry = pack(np.prod(B, axis=1)); result = analyze(B, carry)
    assert not result['carry_in_quadratic_span'] and result['dual_carry_parity'] == 1
    assert result['dual_annihilates_every_affine_and_quadratic_column']


def test_formal_factorization_matches_all_native_words_for_random_quadratics():
    rng = random.Random(2172)
    for n in range(1, 8):
        for _ in range(12):
            matrix = [0]*n
            for i in range(n):
                for j in range(i+1, n):
                    if rng.randrange(2):
                        matrix[i] ^= 1 << j; matrix[j] ^= 1 << i
            linear = rng.randrange(1 << n); factors, phase, rank = factor_quadratic(matrix, linear)
            assert rank == 2*len(factors)
            for word in range(1 << n):
                left = (linear & word).bit_count() & 1
                for i in range(n):
                    for j in range(i+1, n):
                        left ^= (matrix[i] >> j & 1)*(word >> i & 1)*(word >> j & 1)
                right = (phase & word).bit_count() & 1
                for a, b in factors:
                    right ^= ((a & word).bit_count() & 1)*((b & word).bit_count() & 1)
                assert left == right


def test_AND_inputs_are_free_but_formal_MAJ_XOR_inputs_need_not_be():
    B = np.asarray(list(product(range(2), repeat=3)), dtype=np.int64); a, b, c = B.T
    AND = analyze(B, pack(a*b)); MAJ = analyze(B, pack((a*b) ^ (a*c) ^ (b*c)))
    assert AND['formal_AND_factor_count'] == 1 and AND['all_formal_AND_factors_have_free_integer_Boolean_inputs']
    assert MAJ['formal_AND_factor_count'] == 1 and not MAJ['all_formal_AND_factors_have_free_integer_Boolean_inputs']
    # This does NOT exclude the known one-output MAJ QUBO. It only rejects
    # incorrectly treating its virtual XOR factors as free AND inputs.
    assert MAJ['anchored_MAJ_mapping_all_factors_free'] and MAJ['anchored_full_care_carry_identity_verified']
    assert len(MAJ['anchored_count_forms']) == 1


def test_targeted_anchor_synthesizes_three_real_Boolean_inputs_for_virtual_XORs():
    B = np.asarray(list(product(range(2), repeat=3)), dtype=np.int64)
    problem = prepare_full_care(B); result = find_anchor(problem, B, 1 ^ 4, 2 ^ 4, seconds=2)
    assert result['status'] == 'exact_full_care_three_readout_anchor'
    views = [problem['A'] @ np.asarray(f) for f in result['input_forms']]
    assert all(np.all((v == 0) | (v == 1)) for v in views)
    assert np.array_equal(views[0] ^ views[1], B[:, 0] ^ B[:, 2])
    assert np.array_equal(views[0] ^ views[2], B[:, 1] ^ B[:, 2])


def test_large_care_minor_sees_late_high_orbit_without_raising_legacy_guard():
    small = np.asarray(list(product(range(2), repeat=3)), dtype=np.int64)
    B = np.column_stack((np.tile(small, (1026, 1)), np.zeros(8208, dtype=np.int64)))
    B[-8:, 3] = 1
    problem = prepare_full_care(B)
    assert problem['bounded_minor_full_care'] and max(problem['minor_rows']) >= 8200
    assert problem['C'].shape == (8208, 5)
    value = B[:, 0]*B[:, 3]; coefficient = problem['numerator'] @ value[problem['minor_rows']]
    # This product is not generally an affine wire: only validate that the
    # exact minor preserves ALL rows rather than silently keeping a prefix.
    assert np.array_equal(problem['C'] @ value[problem['minor_rows']], problem['A'] @ coefficient)


def test_targeted_anchor_handles_nonunimodular_minor_with_exact_integer_heights():
    initial = [[0, 0, 0, 0]]+[[int(i != j) for j in range(4)] for i in range(4)]
    B = np.asarray([*initial, *product(range(2), repeat=4)], dtype=np.int64)
    problem = prepare_full_care(B); assert problem['denominator'] == 3
    result = find_anchor(problem, B, 1 ^ 4, 2 ^ 4, seconds=2)
    assert result['status'] == 'exact_full_care_three_readout_anchor'
    assert result['minor_denominator'] == 3
    actual = [problem['A'] @ np.asarray(f) for f in result['input_forms']]
    assert all(np.all((v == 0) | (v == 1)) for v in actual)
    assert np.array_equal(actual[0] ^ actual[1], B[:, 0] ^ B[:, 2])
    assert np.array_equal(actual[0] ^ actual[2], B[:, 1] ^ B[:, 2])

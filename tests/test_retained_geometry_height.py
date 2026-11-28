import itertools
import numpy as np
import pytest
from scripts.search_retained_geometry_height import (
    reduce_xor_rows, height_system, derive_height_cut, add_height_cut,
    exact_height_form, build_geometry, build_joint_geometry)
from scripts.weighted_interval_cnf import WeightedCNF


def evaluate(cnf, values):
    assignment = dict(values); assignment[cnf.truth] = True
    def lit(v): return assignment[abs(v)] == (v > 0)
    for kind, z, *inputs in cnf.definitions:
        bits = [lit(v) for v in inputs]
        assignment[z] = (bits[0] ^ bits[1]) if kind == 'xor' else (
            all(bits) if kind == 'and' else sum(bits) >= 2)
    return all(any(lit(v) for v in clause) for clause in cnf.clauses), assignment


def test_sparse_xor_elimination_is_equivalent_including_contradictions():
    rng = np.random.default_rng(1060)
    for _ in range(80):
        rows = [(int(rng.integers(0, 64)), int(rng.integers(0, 2))) for _ in range(7)]
        reduced = reduce_xor_rows(rows)
        for x in range(64):
            check = lambda eqs: all(((row & x).bit_count() & 1) == rhs for row, rhs in eqs)
            assert check(rows) == check(reduced)


def test_height_farkas_cut_signs_and_global_validity():
    # S = 2*b must be <=3, so parity b=1 is possible (height0).
    # Instead C=4 has no feasible b=1; 4*(P+2H)<=3,H>=0.
    C = np.asarray([[4]], dtype=np.int64)
    cut = derive_height_cut(C, [1], [1, 2], [-1, -8])
    assert cut['weights'] == [4] and cut['bound'] == 3
    for P, H in itertools.product((0, 1), repeat=2):
        F, rhs = height_system(C, [P])
        if np.all(F @ np.asarray([H]) >= rhs): assert 4 * P <= 3
    with pytest.raises(ValueError): derive_height_cut(C, [0], [1, 2], [-1, -8])
    with pytest.raises(ValueError): derive_height_cut(C, [1], [1, 2], [-1, -7])


def test_signed_height_cut_encoding_matches_exact_inequality():
    cnf = WeightedCNF(3)
    cut = dict(weights=[-4, 3, 7], bound=2)
    add_height_cut(cnf, [1, -2, 3], cut)
    for bits in itertools.product((False, True), repeat=3):
        expected = -4 * bits[0] + 3 * (not bits[1]) + 7 * bits[2] <= 2
        assert evaluate(cnf, {j + 1: b for j, b in enumerate(bits)})[0] == expected


def test_binary_heights_reconstruct_all_signed_coefficient_forms():
    B = np.asarray([[1, 0, 0], [1, 0, 1], [1, 1, 0], [1, 1, 1]], dtype=np.int64)
    minor = [0, 1, 2]
    M = np.asarray([[1, 0, 0], [-1, 0, 1], [-1, 1, 0]], dtype=np.int64)
    C = B @ M
    for c in itertools.product(range(-3, 4), repeat=3):
        S = B @ c
        if c[0] % 2 or np.any((S < 0) | (S > 3)): continue
        b = S[minor]; P = b % 2; H = b // 2
        result = exact_height_form(M, C, P, [(c[2] // 2) & 1], [2], H)
        assert result is not None and np.array_equal(result, c)
    assert exact_height_form(M, C, [0, 0, 0], [1], [2], [0, 0, 0]) is None


@pytest.mark.parametrize('reduce', [False, True])
def test_geometry_master_and_minor_parities_match_direct_equations(reduce):
    # Three odd coefficients, one retained-coordinate high bit.
    B = np.asarray([[1, 0, 0, 0], [1, 0, 1, 0], [1, 1, 0, 0], [1, 1, 1, 1]])
    arrays = dict(Bfull=B, active_columns=np.arange(4), count_minor=np.arange(4),
                  retained_coefficient_axes=np.asarray([3]),
                  quadratic=np.asarray([[1], [2], [3]], dtype=np.uint64),
                  linear=np.asarray([[2]], dtype=np.uint64), target=np.asarray([1], dtype=np.uint64))
    cnf, odd, gamma, P, _ = build_geometry(arrays, dict(quadratic_dimension=2), reduce=reduce)
    for bits in itertools.product((False, True), repeat=4):
        expected = ((bits[0] * bits[1]) ^ (3 * bits[1] * bits[2]) ^
                    (2 * bits[0] * bits[2]) ^ (2 * bits[3])) == 1
        feasible, assignment = evaluate(cnf, {j + 1: b for j, b in enumerate(bits)})
        assert feasible == expected
        parities = [int(assignment[abs(v)] == (v > 0)) for v in P]
        assert np.array_equal(parities, B[:, 1:] @ np.asarray(bits[:3], dtype=int) % 2)


def test_joint_geometry_xors_counts_and_removes_only_output_permutation():
    B = np.asarray([[1, 0, 0], [1, 0, 1], [1, 1, 0]], dtype=np.int64)
    arrays = dict(Bfull=B, active_columns=np.arange(3), count_minor=np.arange(3),
                  retained_coefficient_axes=np.asarray([], dtype=int),
                  quadratic=np.asarray([[1]], dtype=np.uint64),
                  linear=np.zeros((0, 1), dtype=np.uint64), target=np.asarray([1], dtype=np.uint64))
    cnf, odd, gamma, P, _ = build_joint_geometry(arrays, dict(quadratic_dimension=1), outputs=2)
    for bits in itertools.product((False, True), repeat=4):
        left = int(bits[0]) + 2 * int(bits[1]); right = int(bits[2]) + 2 * int(bits[3])
        expected = ((bits[0] and bits[1]) ^ (bits[2] and bits[3])) and left <= right
        assert evaluate(cnf, {j + 1: b for j, b in enumerate(bits)})[0] == expected


def test_joint_count_verifier_replays_actual_carry_and_global_nonnegative_roots():
    from scripts.search_retained_joint_geometry import verify_joint_counts
    A = np.asarray([[1, *bits] for bits in itertools.product((0, 1), repeat=3)], dtype=np.int64)
    x, y, z = A[:, 1:].T
    forms = np.asarray([[0, 1, 1, 0], [0, 0, 0, 1], [0, 0, 0, 1]])
    old = A @ forms.T // 2
    minor = [0, 1, 2, 4]
    inverse = np.rint(np.linalg.inv(A[minor])).astype(np.int64)
    arrays = dict(A=A, parent_inverse=inverse, parent_minor=minor, old=old,
                  teacher_forms=forms, Bfull=A, active_columns=np.arange(4), carry=x * y)
    result = verify_joint_counts(arrays, dict(retained_teacher_indices=[], removed_mask=7),
                                 [forms[0], forms[1]])
    assert result['outputs'] == 2 and result['all_actual_care_ranges_and_carry_parity_verified']
    from scripts.polish_streaming_fixed_leaf import features
    words = np.arange(1 << 5, dtype=np.uint64)
    _, X = features(words, 5)
    energy = X @ result['integer_cell']['coefficients']
    assert np.all(energy >= 0)
    for row in range(8):
        # features uses low bits in original coordinate order.
        word = sum(int(A[row, j + 1]) << j for j in range(3)) + (int(x[row] * y[row]) << 3)
        assert energy[word] == 0

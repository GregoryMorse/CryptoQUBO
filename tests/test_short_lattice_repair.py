import itertools
import numpy as np
from compiler.short_lattice_repair import canonical_directions, native_cap_rows, enumerate_repairs


def test_research_entry_module_imports():
    from scripts.scan_short_semantic_lattice_repairs import run
    assert callable(run)


def test_canonical_direction_union_identifies_sign_and_duplicate_rows():
    a = canonical_directions([[1, 2], [-1, -2]], [[0, -2], [0, 0], [1, 2]])
    assert a.tolist() == [[0, 2], [1, 2]]


def test_native_coefficient_cap_does_not_cap_constant():
    D = np.array([[1, 10000]])
    rows, slack = native_cap_rows(D, [0, 99999], 2)
    result = enumerate_repairs(rows, slack)
    assert result['complete'] and result['single_repairs'] == [0, 1]
    assert [0, 0] in result['pair_repairs']


def test_bitsets_match_exhaustive_exact_pair_arithmetic():
    rng = np.random.default_rng(5)
    for _ in range(20):
        A = rng.integers(-3, 4, size=(9, 5))
        slack = rng.integers(-3, 5, size=9)
        image = np.c_[A, -A]
        expected = [[i, j] for i, j in itertools.combinations_with_replacement(range(10), 2)
                    if np.all(slack + image[:, i] + image[:, j] >= 0)]
        result = enumerate_repairs(A, slack)
        assert result['complete']
        assert result['pair_repairs'] == expected
        assert result['single_repairs'] == [i for i in range(10) if np.all(slack + image[:, i] >= 0)]
        for left, used in enumerate(result['left_exclusion_rows']):
            surviving = [right for right in range(left, 10)
                         if all(slack[r] + image[r, left] + image[r, right] >= 0 for r in used)]
            assert surviving == [right for i, right in expected if i == left]


def test_two_moves_can_repair_when_neither_single_move_does():
    result = enumerate_repairs(np.array([[1, 1]]), np.array([-2]))
    assert result['complete'] and not result['single_repairs']
    assert result['pair_repairs'] == [[0, 0], [0, 1], [1, 1]]


def test_independent_dense_cover_replay_rejects_a_missing_exclusion():
    from copy import deepcopy
    import pytest
    from scripts.audit_short_semantic_lattice_repairs import verify_cover
    A = np.array([[1]])
    s = np.array([-3])
    proof = enumerate_repairs(A, s)
    assert verify_cover(A, s, proof)['all_pairs_covered']
    bad = deepcopy(proof)
    bad['left_exclusion_rows'][0] = []
    with pytest.raises(ValueError):
        verify_cover(A, s, bad)

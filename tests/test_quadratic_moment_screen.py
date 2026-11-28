from itertools import product
import numpy as np
from compiler.quadratic_moment_screen import features, analyze, spectral_candidates


def word(H):
    return sum(int(v) << i for i,v in enumerate(H))


def test_symmetric_band_has_equal_first_but_nonzero_second_moments():
    B = np.asarray(list(product((0, 1), repeat=7)), dtype=np.int64)
    S = B.sum(axis=1); H = ((S >= 2) & (S <= 5)).astype(np.int64)
    result = analyze(features(B), word(H))
    assert not any(result['first_moment_numerators'])
    assert any(result['second_moment_numerators'])
    assert not result['two_bit_affine_count_band_excluded']
    positive = spectral_candidates(B,H)['positive']
    assert positive is not None
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    count = A @ np.asarray(positive['form'], dtype=np.int64)
    assert np.all((count >= 0) & (count <= 7))
    assert np.array_equal((((count//2) ^ (count//4)) & 1) ^ positive['output_phase'], H)


def test_three_input_parity_has_an_independent_quadratic_moment_witness():
    B = np.asarray(list(product((0, 1), repeat=3)), dtype=np.int64); H = B.sum(axis=1) & 1
    result = analyze(features(B), word(H))
    assert result['strict_quadratic_separator_excluded']
    weights = np.where(H == 0, 4, -4)
    assert not np.any(weights @ B)
    assert not np.any((B*weights[:,None]).T @ B)
    assert spectral_candidates(B,H)['positive'] is None
    assert not result['arbitrary_multioutput_QUBOs_excluded']


def test_a_new_coordinate_can_remove_the_degree_two_obstruction():
    B = np.asarray(list(product((0, 1), repeat=3)), dtype=np.int64); H = B.sum(axis=1) & 1
    augmented = np.column_stack((B, H))
    assert analyze(features(B), word(H))['two_bit_affine_count_band_excluded']
    assert not analyze(features(augmented), word(H))['two_bit_affine_count_band_excluded']

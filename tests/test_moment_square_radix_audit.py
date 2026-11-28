from scripts.audit_moment_square_radices import reconstruct, log_series_moments
from compiler.moment_radix import image_counts


def test_independent_formal_log_reconstructs_known_affine_output():
    counts = image_counts([1,3,4],9,13)
    assert reconstruct(counts,13,3,0) == ((1,3,4),9)


def test_independent_formal_log_has_rademacher_fourth_cumulant():
    coefficients = log_series_moments([1,0,1,0,1],13)
    assert coefficients[2] * 2 % 13 == 1
    assert coefficients[4] * 24 % 13 == -2 % 13


def test_independent_formal_log_rejects_unique_twenty_nine_measure():
    counts = [int(any(x*x % 29 == y for x in range(29))) for y in range(29)]
    counts[0] += 1
    assert reconstruct(counts,29,4,0) is None

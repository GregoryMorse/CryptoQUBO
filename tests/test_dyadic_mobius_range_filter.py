from scripts.search_dyadic_mobius_range_filter import (
    filter_energy,
    quadratic_features,
)


def test_quadratic_feature_order_and_energy():
    # Constant, three linears, then (0,1), (0,2), (1,2).
    bits = (1, 0, 1)
    assert quadratic_features(bits).tolist() == [1, 1, 0, 1, 0, 1, 0]
    coefficients = (3, 2, 5, -1, 7, 11, 13)
    assert filter_energy(coefficients, bits) == 3 + 2 - 1 + 11

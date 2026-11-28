import itertools
import numpy as np
import pytest
from compiler.verified_integer_coordinates import verify_inverse, cap_bounds, exact_coordinates


def test_exact_inverse_orientation_and_native_reconstruction():
    C = np.array([[1, 2, 3], [0, 1, 2]])
    U = np.array([[1, -2], [0, 1]])
    verify_inverse(C[:, :2], U, 1)
    assert exact_coordinates(np.array([3, 4]) @ C, C, [0, 1], U, 1).tolist() == [3, 4]
    with pytest.raises(ValueError):
        verify_inverse(C[:, :2], U.T, 1)
    with pytest.raises(ValueError):
        exact_coordinates(np.array([3, 10, 18]), C, [0, 1], U, 1)


def test_cap_bounds_cover_every_native_point_not_a_local_box():
    H = np.array([[1, 2], [0, 1]])
    U = np.array([[1, -2], [0, 1]])
    bound = cap_bounds(U, 1, 4)
    assert bound.tolist() == [4, 12]
    for q in itertools.product(range(-4, 5), repeat=2):
        z = exact_coordinates(np.array(q), H, [0, 1], U, 1)
        assert np.all(np.abs(z) <= bound)


def test_fractional_lattice_coordinates_are_not_rounded_into_membership():
    C = np.array([[2, 0], [0, 1]])
    U = np.array([[1, 0], [0, 2]])
    assert exact_coordinates(np.array([4, 3]), C, [0, 1], U, 2).tolist() == [2, 3]
    with pytest.raises(ValueError):
        exact_coordinates(np.array([3, 3]), C, [0, 1], U, 2)


def test_flint_inverse_is_replayed_on_both_sides():
    pytest.importorskip('flint')
    from compiler.verified_integer_coordinates import inverse_numerator
    assert inverse_numerator([[1, 2], [0, 1]], 2).tolist() == [[2, -4], [0, 2]]
    with pytest.raises(ValueError):
        inverse_numerator([[3, 0], [0, 1]], 2)

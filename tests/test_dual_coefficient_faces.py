from itertools import product
import pytest
from scripts.recover_verified_core_proximity import dual_coefficient_face_bounds


def test_integer_signed_face_bounds_are_implied_by_exact_dual_inequality():
    cert=dict(weighted_coefficient_l1=3,shifted_rhs=5,weighted_coefficients=(2,-1))
    bounds=dual_coefficient_face_bounds(cert,2)
    assert bounds==((0,1,2),(1,-1,1))
    for p in product(range(-2,3),repeat=2):
        if 2*p[0]-p[1]>=5:
            assert all(sign*p[j]>=face for j,sign,face in bounds)


def test_zero_budget_recovers_exact_boundary_and_excluded_cap_is_rejected():
    cert=dict(weighted_coefficient_l1=2,shifted_rhs=20,weighted_coefficients=(-2,))
    assert dual_coefficient_face_bounds(cert,10)==((0,-1,10),)
    assert dual_coefficient_face_bounds(cert,11)==((0,-1,10),)
    with pytest.raises(ValueError):dual_coefficient_face_bounds(cert,9)

import pytest
from scripts.analyze_frontier_dual_faces import face_implications


def test_only_exact_equalities_force_saturated_coefficients():
    face=face_implications(8,(1,-1,0),(2,4,7),4)
    assert face['exact_saturated_face'] and face['fixed_coefficients']==((2,4),(4,-4))
    assert not face['strict_integer_obstruction']
    assert face_implications(9,(1,-1,0),(2,4,7),4)['strict_integer_obstruction']
    assert not face_implications(7,(1,-1,0),(2,4,7),4)['fixed_coefficients']
    assert not face_implications(0,(0,0),(1,2),4)['exact_saturated_face']
    with pytest.raises(ValueError):face_implications(8,(1,-1),(2,2),4)
    with pytest.raises(ValueError):face_implications(8,(1.,-1),(2,4),4)

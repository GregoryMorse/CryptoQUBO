import pytest
from scripts.verify_zero_gauge_frontier import verify_scalar_transport
from sat_qubo.shared_inverse_leaf import restrict_coefficients


def test_gauge_transport_verifies_every_scalar_coefficient_and_rejects_tampering():
    q=[2,-1,3,4,-2,5,7];gauge=5;n=3
    changed=list(restrict_coefficients(q,[(i,gauge>>i&1,1-2*(gauge>>i&1))for i in range(n)],n))
    assert verify_scalar_transport(q,changed,n,gauge)['Boolean_cube_bijection']
    for at in range(len(changed)):
        bad=changed.copy();bad[at]+=1
        with pytest.raises(ValueError):verify_scalar_transport(q,bad,n,gauge)

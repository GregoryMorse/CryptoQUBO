import numpy as np
import pytest
from scripts.solve_pair_root_partners import verify_upper


def test_exact_LP_upper_bound_excludes_new_integer_coverage_without_integer_solver_claim():
    A=np.asarray([[1],[1]],dtype=np.int64);Z=np.asarray([0,0]);obj=np.asarray([1])
    cert=dict(scale=1,coverage_upper_bound_numerator=0,lower_row_weights=[],upper_row_weights=[],forced_row_weights=[(0,1)])
    assert verify_upper(A,Z,[0],obj,0,cert)['no_integer_affine_partner_covers_a_new_row_for_this_known_root']
    bad=dict(cert,forced_row_weights=[(0,2)])
    with pytest.raises(ValueError,match='upper bound'):verify_upper(A,Z,[0],obj,0,bad)

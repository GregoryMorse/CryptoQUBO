import numpy as np
import pytest

from scripts.probe_partial_square_lp_recovery import partial_integer_point
from scripts.search_lifted_square_energy_descent import state_table


def test_partial_integer_checkpoint_is_not_a_complete_certificate():
    _bits,matrix,margins,groups = state_table(2,[1],[1],0)
    # E=x+y, zero only at input/output 0; nonnegative with invalid gap 1.
    point = partial_integer_point(matrix,margins,groups,[1,1,0,0],0)
    assert point['approximately_zero_fibers'] == 1
    assert point['exact_integer_partial'] and point['full_cube_separated']
    assert 'status' not in point and point['fiber_minima'] == (0,2)


def test_partial_integer_checkpoint_rejects_floats_and_invalid_cube_points():
    _bits,matrix,margins,groups = state_table(2,[1],[1],0)
    with pytest.raises(ValueError,match='exact integer'):
        partial_integer_point(matrix,margins,groups,[1,1,0.1,0],0)
    with pytest.raises(ValueError,match='complete-cube'):
        partial_integer_point(matrix,margins,groups,np.zeros(4),0)

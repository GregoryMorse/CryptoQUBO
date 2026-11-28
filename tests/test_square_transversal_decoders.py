import pytest
import numpy as np
from scripts.probe_square_transversal_decoders import witness_groups,recover_energy


def test_redundant_source_witnesses_are_optional_not_all_required():
    assert witness_groups([0,1,2,3],[0,1,2,0],3)==[[0,3],[1],[2]]


def test_missing_or_exponential_transversal_input_is_rejected():
    with pytest.raises(ValueError):witness_groups([0,1],[0,1],3)
    with pytest.raises(ValueError):witness_groups(list(range(15)),[0]*5+[1]*5+[2]*5,3)


def test_LP_then_integer_full_cube_recovery_has_real_positive_control():
    bits=np.asarray([[w>>i&1 for i in range(4)]for w in (0,6,7,13)],dtype=np.int64)
    result=recover_energy(bits,[0,6,7,13],np.asarray([0,1,1,1]),np.asarray([0,1]),(0,1,3),(2,),3,8)
    assert result['status']=='integer_full_cube_verified_NEEDS_independent_audit'
    assert result['minimum_invalid_energy']>=1
    assert result['full_cube_assignments']==16

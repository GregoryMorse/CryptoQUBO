import numpy as np
import pytest
from compiler.affine_qubo_elimination import eliminate_integer_affine_coordinates,_energy


def test_domain_root_penalty_repairs_an_invalid_old_boolean_extension():
    # Old Q=1-b2. Reconstruct b2=z0+z1; the multilinear substitution is
    # negative at11. One root penalty gives1-z0-z1+2*z0*z1 exactly.
    old=(-0,0,-1,0,0,0,1)
    U=[[0,1,0],[0,0,1],[0,1,1]]
    result=eliminate_integer_affine_coordinates(old,3,U,exact_multiplier=True)
    bits=((np.arange(4)[:,None]>>np.arange(2))&1)
    assert _energy(result['coefficients'],bits).tolist()==[1,0,0,1]
    assert result['domain_penalty_multiplier']==1 and result['new_auxiliaries']==0


def test_symbolic_bound_has_the_same_zero_set_without_any_cube_solve():
    old=(0,0,-1,0,0,0,1);U=[[0,1,0],[0,0,1],[0,1,1]]
    result=eliminate_integer_affine_coordinates(old,3,U)
    bits=((np.arange(4)[:,None]>>np.arange(2))&1)
    energy=_energy(result['coefficients'],bits)
    assert np.all(energy>=0)and np.flatnonzero(energy==0).tolist()==[1,2]
    assert result['multiplier_method']=='symbolic_L1_bound_no_cube_enumeration'


def test_fractional_reconstruction_is_not_pretended_to_have_integer_root_penalties():
    with pytest.raises(ValueError,match='integer affine'):
        eliminate_integer_affine_coordinates((0,0,0,0),2,[[0,1],[0,.5]])

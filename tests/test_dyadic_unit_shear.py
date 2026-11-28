import itertools
import pytest
from sat_qubo.dyadic_unit_shear import shear_delta,unit_shear,activate_low_prefix_carriers
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from sat_qubo.modular_cache import _zero_auxiliary_vector


@pytest.mark.parametrize('exponent',range(6,13))
def test_uniform_shear_soundness_and_every_lift_fiber_for_any_prefix_shift(exponent):
    modulus=1<<exponent;delta=shear_delta(modulus)
    for prefix in range(1,delta,2):
        for shift in range(8):
            pairs=[unit_shear(modulus,pow(y,-1,modulus),y,shift) for y in (prefix+delta*j for j in range(8))]
            assert all(x*y%modulus==1 for x,y in pairs)
            assert {y for x,y in pairs}=={prefix+delta*j for j in range(8)}


def carrier_leaf(high=False):
    old=compile_shared_inverse_leaf(64);leaf=dict(old,variables=6,auxiliary_bits=1,
        left_weights=(*old['left_weights'],0),right_weights=(*old['right_weights'],0))
    if high:q=tuple(_zero_auxiliary_vector(0,[0,0,0,0,1,1],{(4,5):-2}))
    else:q=tuple(_zero_auxiliary_vector(0,[0,0,0,0,0,3],{(0,1):1,(0,5):-2,(1,5):-2}))
    leaf['coefficients']=q;return leaf


def test_true_low_prefix_carrier_activation_is_verified_without_deleting_a_variable():
    source=carrier_leaf();leaf=activate_low_prefix_carriers(source,(5,))
    assert leaf['variables']==6 and leaf['source_auxiliary_bits']==1 and leaf['auxiliary_bits']==0
    assert leaf['left_weights'][5]==56 and leaf['right_weights'][5]==8
    assert leaf['verification']['unit_pairs']==32 and leaf['verification']['complete_cube_assignments']==64


def test_high_dependent_carrier_and_non_dyadic_moduli_fail_closed():
    with pytest.raises(ValueError,match='low-prefix'):activate_low_prefix_carriers(carrier_leaf(True),(5,))
    for modulus in (32,65,81):
        with pytest.raises(ValueError,match='dyadic'):shear_delta(modulus)
    with pytest.raises(ValueError,match='inverse'):unit_shear(64,3,3,1)

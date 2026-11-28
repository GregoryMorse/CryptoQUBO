import numpy as np
import pytest
from scripts.search_quarter_lift_native_any import needed_quarter_phase,quarter_domain,quarter_decoder
from scripts.probe_dyadic_smaller_digit_lift import make_small_digit_case
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def test_quarter_identity_over_retained_unit_fibers():
    for r in range(3,11):
        modulus=1<<r;D=modulus//4
        y=np.repeat(np.arange(1,modulus,2,dtype=np.int64),4)
        x=np.asarray([pow(int(v),-1,D) for v in y])+D*np.tile(np.arange(4),modulus//2)
        theta=needed_quarter_phase(x,y,D)
        for quarter in range(4):
            assert np.array_equal((x+D*quarter)*y%modulus==1,theta==quarter)


def test_odd_quarter_lifts_are_not_represented_by_old_high_bits():
    assert needed_quarter_phase([1],[9],8).tolist()==[3]
    with pytest.raises(ValueError):needed_quarter_phase([1],[3],8)


def test_reclassify_every_retained_row_not_only_old_valid_rows():
    case=make_small_digit_case(compile_shared_inverse_leaf(512),multiplier=1,d=1)
    domain=quarter_domain(case)
    assert len(domain['matrix'])==4096
    assert len(domain['groups'])==512
    assert set(map(int,domain['needed']))=={0,1,2,3}
    eta=[0]*15;eta[0]=1
    leaf=quarter_decoder(case,tuple(eta))
    assert leaf['left_offset']==(quarter_decoder(case,(0,)*15)['left_offset']+256)%1024
    assert leaf['auxiliary_bits']==sum(not a and not b for a,b in zip(leaf['left_weights'],leaf['right_weights']))

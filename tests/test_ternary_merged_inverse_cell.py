import itertools
import numpy as np
from scripts.search_ternary_merged_inverse_cell import (prefix_table,conditional_table,complete_geometry,
    LOW,EXACT_SEED,verify_and_extend)


def test_low_decoder_and_exact_seed_preserve_every_shared_trit_group():
    inputs,target,features,rhs,groups=prefix_table()
    assert inputs.shape==(88,10) and features.shape==(88,11) and len(groups)==54
    assert np.all(target-features@LOW==3*rhs)
    assert np.all((EXACT_SEED-LOW)%3==0)
    delta=tuple(map(int,(EXACT_SEED-LOW)//3));bits,matrix,valid,groups=conditional_table(delta)
    assert bits.shape==(352,12) and matrix.shape==(352,79)
    assert len(groups)==54 and all(groups)
    assert verify_and_extend((0,)*79,delta) is None


def test_two_carry_ports_represent_all_high_digits_even_without_integer_coefficients():
    for delta in ((0,)*11,(1,)*11,(2,)*11):
        _bits,_matrix,valid,groups=conditional_table(delta)
        assert valid.sum()>=88
        assert all(groups)


def test_entire_prefix_graph_is_exact_and_nonnegative():
    bits,matrix,energy=complete_geometry()
    assert bits.shape==(4096,12) and matrix.shape==(4096,79)
    assert energy.min()==0 and np.count_nonzero(energy==0)==352


def test_merged_inverse_formula_covers_all_units_and_has_nonzero_radix_weights():
    for s,t,u,v,w in itertools.product((-1,1),(-1,0,1),(-1,0,1),(-1,0,1),(-1,0,1)):
        x=(s+3*t+9*u+27*v+81*w)%243
        W=s*(2*t*u+3*u*u+6*t*v)
        y=(s-30*t-9*u-27*v-81*w+90*s*t*t+27*W)%243
        assert x*y%243==1
    # High-label shifts are multiples81 and cannot cancel any existing
    # exposed Mt/Mu/Z weights or the new high-carry radix weights81/81.
    for base in (207,27,54):
        assert all((base+81*d)%243 for d in range(3))

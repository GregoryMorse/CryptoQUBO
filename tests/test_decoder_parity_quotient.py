import pytest
import numpy as np
from compiler.decoder_parity_quotient import quotient,linear_quotient,project_word,decode
from scripts.probe_native_parity_quotient import one_flip_energies
from scripts.polish_streaming_fixed_leaf import features


def test_order_two_parity_quotient_preserves_affine_decoders_and_free_modes():
    decoder=dict(modulus=16,left_offset=3,right_offset=5,
                 left_weights=[2,8,8,8,0],right_weights=[4,0,0,0,8],target=1)
    reduced,mapping=quotient(decoder,4,[1,2,3])
    assert mapping['core_bits']==2 and mapping['free_high_bits']==1
    assert (reduced['left_offset'],reduced['right_offset'])==(3,5)
    for word in range(16):
        for high in range(2):
            assert decode(word|(high<<4),decoder)==decode(project_word(word,mapping)|(high<<2),reduced)
    assert mapping['QUBO_feasibility_or_degree_preservation_NOT_claimed']


def test_both_joint_columns_and_the_order_two_condition_are_checked():
    d=dict(modulus=16,left_offset=1,right_offset=3,left_weights=[8,8],right_weights=[0,4])
    with pytest.raises(ValueError,match='joint columns'):quotient(d,2,[0,1])
    d['right_weights']=[0,0];d['left_weights']=[4,4]
    with pytest.raises(ValueError,match='order two'):quotient(d,2,[0,1])
    with pytest.raises(ValueError,match='distinct core'):quotient(d,2,[0,0])


def test_R1_energies_include_base_energy_and_match_literal_quadratics():
    words=[1,3,5];bits,Z=features(words,3)
    q=np.asarray([2.25,-3.,4.,5.,-6.,7.,8.])
    energies=one_flip_energies(q,bits,Z)
    for row,word in enumerate(words):
        for axis in range(3):
            _,F=features([word^(1<<axis)],3)
            assert energies[row,axis]==pytest.approx(float((F@q)[0]))


def test_even_four_state_kernel_quotient_preserves_both_affine_decoders():
    d=dict(modulus=16,left_offset=3,right_offset=5,
           left_weights=[2]+[8]*7+[0],right_weights=[4]+[0]*7+[8],target=1)
    reduced,mapping=linear_quotient(d,8,range(1,8),15)
    assert mapping['core_bits']==7 and mapping['eliminated_axis']==4
    for word in range(256):
        assert project_word(word,mapping)==project_word(word^30,mapping)
        for high in range(2):
            assert decode(word|(high<<8),d)==decode(project_word(word,mapping)|(high<<7),reduced)
    with pytest.raises(ValueError,match='even-weight'):
        linear_quotient(d,8,range(1,8),7)

import pytest
from compiler.decoder_count_quotient import quotient,project_word
from compiler.decoder_parity_quotient import decode
from scripts.probe_native_parity_quotient import potential_port_accounting


def test_full_count_projection_preserves_offsets_and_each_free_mode():
    old=dict(modulus=32,left_offset=7,right_offset=9,
        left_weights=[2,2,2,2,8,8,16],right_weights=[4,4,4,4,0,0,16])
    new,mapping=quotient(old,6,[(0,1,2,3),(4,5)])
    assert mapping['core_bits']==5
    assert mapping['free_high_bits']==1
    for word in range(64):
        projected=project_word(word,mapping)
        for high in range(2):
            assert decode(word|(high<<6),old)==decode(projected|(high<<5),new)
    assert new['left_offset']==7 and new['right_offset']==9


def test_equal_left_weights_do_not_allow_different_right_columns():
    old=dict(modulus=16,left_offset=0,right_offset=0,
             left_weights=[8,8,8],right_weights=[0,0,4])
    with pytest.raises(ValueError):quotient(old,3,[(0,1,2)])


def test_overlapping_groups_are_not_a_valid_coordinate_projection():
    old=dict(modulus=16,left_weights=[8]*4,right_weights=[0]*4)
    with pytest.raises(ValueError):quotient(old,4,[(0,1),(1,2)])


def test_zero_weight_count_coordinates_are_not_omitted_from_variable_accounting():
    old=dict(modulus=16,left_offset=3,right_offset=5,
             left_weights=[8]*7,right_weights=[0]*7)
    reduced,mapping=quotient(old,7,[tuple(range(7))])
    metrics=potential_port_accounting(reduced,mapping['core_bits'])
    assert metrics['native_zero_decoder_state_coordinates']==[1,2]
    assert metrics['potential_disjoint_ports_if_an_energy_exists']==3
    assert metrics['potential_total_variables_including_zero_weight_states']==5


@pytest.mark.parametrize('code',[[0,1,3,2,6,7,5,4],[0,1,3,7,5,4,6,2],[3,1,0,2,6,7,5,4]])
def test_gray_and_nonlinear_count_codes_preserve_literal_arithmetic(code):
    old=dict(modulus=32,left_offset=7,right_offset=9,left_weights=[16]*7+[16],right_weights=[0]*7+[16])
    new,mapping=quotient(old,7,[tuple(range(7))],[code])
    assert new['left_weights'][:3]==[16,16,16]
    assert not potential_port_accounting(new,3)['native_zero_decoder_state_coordinates']
    for word in range(128):
        new_word=project_word(word,mapping)
        for high in range(2):assert decode(word|(high<<7),old)==decode(new_word|(high<<3),new)


def test_nonlinear_count_code_rejects_a_nonaffine_parity_decoder():
    old=dict(modulus=16,left_offset=0,right_offset=0,left_weights=[8]*7,right_weights=[0]*7)
    with pytest.raises(ValueError):quotient(old,7,[tuple(range(7))],[[1,0,2,3,4,5,6,7]])

import itertools
import numpy as np
import pytest

from sat_qubo.shared_inverse_leaf import binary_unit_decoder_ports, compile_shared_inverse_leaf
from scripts.probe_dyadic_joint_orbit_lift import (
    certificate, child_decoder, geometry, outside_separation, required_semantic, small_control,
)


@pytest.mark.parametrize('states', [0,1,2,3])
def test_dynamic_high_phase_and_orbit_are_exact_for_every_assignment(states):
    g=geometry(small_control(), states)
    for phase in itertools.product((0,1), repeat=2):
        leaf=child_decoder(g, phase)
        required=required_semantic(g, phase)
        for row, word in enumerate(g['words']):
            for orbit in (0,1):
                bits=[(int(word) >> j) & 1 for j in range(g['core'])]+[orbit]
                x=(leaf['left_offset']+sum(a*b for a,b in zip(bits,leaf['left_weights'])))%8
                y=(leaf['right_offset']+sum(a*b for a,b in zip(bits,leaf['right_weights'])))%8
                assert int(x*y%8 != 1)==required[row]
        assert binary_unit_decoder_ports(leaf,'right')[-1]==(2,g['core'],False)


def test_zero_energy_control_has_complete_coverage_without_a_separator():
    g=geometry(small_control(),0)
    leaf=certificate(g,(0,0),(0,0))
    assert leaf['variables']==2 and leaf['verification']['unit_pairs']==4
    assert leaf['metrics']['maxQ']==0


def test_complemented_state_control_is_an_exact_integer_qubo():
    g=geometry(small_control(),1)
    leaf=certificate(g,(1,1),(-1,-1,2,1))
    assert leaf['verification']['unit_pairs']==4 and leaf['metrics']['maxQ']==2
    assert leaf['auxiliary_bits']==0
    with pytest.raises(ValueError,match='semantic state parity'):
        certificate(g,(1,1),(0,0,0,0))


def test_parent_all_semantic_words_and_outside_false_zeros_are_checked():
    g=geometry(compile_shared_inverse_leaf(128),1)
    assert len(g['carry'])>=len(g['parent_audit']['all_zero_words'])
    assert len(g['words'])==len(g['carry'])*2
    assert len(g['groups'])==64
    count=outside_separation(g,[0]*g['matrix'].shape[1],exact=True)[1]
    assert count==int((~g['parent_valid']).sum())*2
    assert count>0


@pytest.mark.parametrize('parent', [16,32,64,256,512,1024])
def test_known_parent_binary_interface_is_preserved_under_arbitrary_high_lifts(parent):
    g=geometry(compile_shared_inverse_leaf(parent),1)
    phase=tuple(j%2 for j in range(g['old']+1)); leaf=child_decoder(g,phase)
    assert len(binary_unit_decoder_ports(leaf,'right'))==parent.bit_length()-1
    assert len(leaf['left_weights'])==g['old']+2
    assert all(a or b for a,b in zip(leaf['left_weights'],leaf['right_weights']))
    # Check actual arithmetic, including both orbit phases, not merely labels.
    rhs=required_semantic(g,phase)
    for row in np.linspace(0,len(g['words'])-1,min(128,len(g['words'])),dtype=int):
        word=int(g['words'][row])
        for orbit in (0,1):
            bits=[(word>>j)&1 for j in range(g['core'])]+[orbit]
            x=leaf['left_offset']+sum(a*b for a,b in zip(bits,leaf['left_weights']))
            y=leaf['right_offset']+sum(a*b for a,b in zip(bits,leaf['right_weights']))
            assert int(x*y%(2*parent)!=1)==rhs[row]


def test_repeated_top_digit_parent_is_allowed_without_claiming_a_binary_interface():
    g=geometry(compile_shared_inverse_leaf(128),1)
    assert g['binary_input_preserved'] is False
    leaf=child_decoder(g,(0,)*(g['old']+1))
    assert leaf['binary_input_preserved'] is False
    with pytest.raises(ValueError):
        binary_unit_decoder_ports(leaf,'right')


def test_finite_memory_guard():
    with pytest.raises(ValueError,match='<=20 physical'):
        geometry(compile_shared_inverse_leaf(2048),1)

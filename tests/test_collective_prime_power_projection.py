import itertools

import numpy as np

from scripts.probe_collective_prime_power_state_projection import decoder_projections,ProjectedWindow,full_decoder_unit9,full_decoder
import pytest
from scripts.census_prime_power_cell_affine_coordinates import affine_state_changes
from sat_qubo.ternary_radix_qubo import (TERNARY243_RECHARTED_CORRECTION_CELL,TERNARY243_RECHARTED_CORRECTION_DECODER,
                                      TERNARY243_MERGED_CORRECTION_CELL,TERNARY243_MERGED_CORRECTION_DECODER)


def test_decoder_matching_finds_three_binary_states_and_proves_two_impossible():
    forms=[(0,1,0,0),(1,-1,0,0),(0,0,1,0),(1,0,-1,0),(0,0,0,1),(1,0,0,-1)]
    projections,proof=decoder_projections(forms,(0,1,2,4),input_ports=0,maximum=32)
    assert projections
    assert min(p['state_ports'] for p in projections)==3
    assert proof['projections_by_state_count'][2]['enumeration_complete']
    assert proof['projections_by_state_count'][2]['returned']==0
    bits=np.asarray(list(itertools.product((0,1),repeat=3)))
    for p in projections:
        selected=np.column_stack([f[0]+bits@np.asarray(f[1:]) for f in p['forms']])
        assert np.array_equal(bits@np.asarray((1,2,4))%9,(p['decoder'][0]+selected@np.asarray(p['decoder'][1:]))%9)


def test_five_state_identity_projection_reproduces_published_cell_and_leaf():
    decoder=TERNARY243_RECHARTED_CORRECTION_DECODER
    forms=[]
    for i in range(7,12):
        form=[0]*13;form[i+1]=1;forms.append(form)
    complete=full_decoder_unit9(decoder)
    projection=dict(forms=forms,weights=list(complete[8:]),decoder=complete,state_ports=5)
    parent=dict(source_coefficients=TERNARY243_RECHARTED_CORRECTION_CELL,source_decoder=decoder)
    window=ProjectedWindow(parent,projection)
    audit=window.verify(TERNARY243_RECHARTED_CORRECTION_CELL)
    assert audit and len(audit['raw_zero_words'])==64
    leaf=window.compile(TERNARY243_RECHARTED_CORRECTION_CELL)
    assert leaf['variables']==23 and leaf['semantic_unit_pairs']==162
    assert leaf['max_abs_coefficient']==12 and leaf['nonzero_coefficients']==86
    assert window.right[9]==207  # 180 + 27*Mt, not 27*Mt alone.


@pytest.mark.parametrize('unit',(1,3,9))
def test_refined_decoder_units_reproduce_identical_certified_polynomial(unit):
    decoder=TERNARY243_RECHARTED_CORRECTION_DECODER
    forms=[]
    for i in range(7,12):
        form=[0]*13;form[i+1]=1;forms.append(form)
    complete=full_decoder(decoder,unit)
    projection=dict(forms=forms,weights=list(complete[8:]),decoder=complete,state_ports=5,decoder_unit=unit)
    window=ProjectedWindow(dict(source_coefficients=TERNARY243_RECHARTED_CORRECTION_CELL,source_decoder=decoder),projection)
    leaf=window.compile(TERNARY243_RECHARTED_CORRECTION_CELL)
    assert window.right==(34,123,231,153,99,216,216,162,162,207,108,54,81,81)
    assert leaf['variables']==23 and len(leaf['expected_raw_zero_words'])==256


def test_modular_nonunit_pivots_require_exact_decoder_division():
    forms=[(0,1,3),(1,-1,-3)]
    changes=affine_state_changes(forms,(0,0,2),input_ports=1)
    assert changes==[]
    changes=affine_state_changes(forms,(0,0,6),input_ports=1)
    assert changes and all(r['pivot']==3 for r in changes)


def test_individually_surviving_aliases_are_not_joint_semantic_coverage():
    forms=[(0,1,0),(1,-1,0),(0,0,1),(1,0,-1),
           (0,2,0),(1,-2,0),(0,0,2),(1,0,-2)]
    bits=np.asarray(((0,0),(1,0),(0,1)))
    projections,proof=decoder_projections(forms,(0,2,2),input_ports=0,maximum=96,
        source_bits=bits,groups=((0,),(1,2)))
    for p in projections:
        values=np.column_stack([f[0]+bits@np.asarray(f[1:]) for f in p['forms']])
        good=np.all((values==0)|(values==1),axis=1)
        assert good[0] and (good[1] or good[2])
    assert proof['joint_semantic_alias_compatibility_checked']


def test_zero_weight_input_copy_is_shared_with_left_port_not_a_hidden_auxiliary():
    parent=dict(source_coefficients=TERNARY243_MERGED_CORRECTION_CELL,
                source_decoder=TERNARY243_MERGED_CORRECTION_DECODER)
    # Exact ALL-chart affine projection from the finite decoder matching
    # control. Its e weight is234+9*1=243. No separator is assumed.
    forms=[[0,0,-1,0,0,1,0,0,1,0,0,0,0],
           [0,0,0,0,1,1,0,0,1,-1,-1,0,0],
           [0,1,0,0,1,1,0,0,0,-2,0,0,0],
           [0,-1,-1,0,-1,0,1,0,0,1,1,-1,2]]
    decoder=(15,18,20,21,0,1,9,0,2,12,24,18)
    window=ProjectedWindow(parent,dict(forms=forms,decoder=decoder,state_ports=4))
    assert window.removed_copy_ports==(4,)
    assert window.total_variables==21 and len(window.right)==12
    assert all(window.right) and window.shift[4]==0
    assert len(window.groups)==54
    assert window.verify((0,)*67) is None

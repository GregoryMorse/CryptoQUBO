import numpy as np
import pytest
from compiler.rational_boolean_coordinates import enumerate_forms,project


def test_full_cube_census_is_complete_and_contains_only_constant_and_literals():
    B=np.asarray([[w >> i&1 for i in range(3)] for w in range(8)],dtype=np.int64)
    p=enumerate_forms(B,batch=64)
    assert p['complete'] and p['minor_value_vectors_tested']==8
    assert {(tuple(f['numerator']),f['denominator']) for f in p['forms']}=={
        ((0,0,0,0),1),((0,1,0,0),1),((0,0,1,0),1),((0,0,0,1),1)}


def test_fractional_Boolean_wire_is_found_outside_integer_character_model():
    words=[w for w in range(16) if not w.bit_count()%2]
    B=np.asarray([[w >> i&1 for i in range(4)] for w in words],dtype=np.int64)
    p=enumerate_forms(B,batch=64)
    assert p['complete'] and p['rational_noninteger_forms']>0
    assert any(tuple(f['numerator'])==(0,1,1,1,-1) and f['denominator']==2 for f in p['forms'])
    # This is only a coordinate arithmetic control, NOT a claimed QUBO leaf.
    parent=dict(modulus=5,target=1,variables=4,auxiliary_bits=0,coefficients=[0]*11,
        left_offset=1,right_offset=1,left_weights=[1,1,1,4],right_weights=[0]*4)
    form=dict(numerator=[0,1,1,1,-1],denominator=2)
    proposals=project(parent,words,form)
    assert proposals and all(p['proposed_variables']<4 for p in proposals)
    assert all(not p['separator_constructed'] and p['quadraticity_NOT_assumed'] for p in proposals)


def test_nonboolean_or_nonunit_denominator_is_rejected():
    p=dict(modulus=6,target=1,variables=2,auxiliary_bits=0,coefficients=[0]*4,
        left_offset=0,right_offset=0,left_weights=[1,1],right_weights=[1,1])
    with pytest.raises(ValueError):project(p,[0,1],dict(numerator=[0,1,1],denominator=2))

import itertools
import numpy as np
import pytest
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from scripts.search_dyadic_controller_coupled_sat_lp import (make_full_case,full_decoder,embed_numeric_projection,
    make_all_physical_case,all_physical_decoder,embed_numeric_extra_coordinate)
from scripts.probe_dyadic_repeated_input_lift import required,make_case,repeated_digit_carry_effect
from scripts.search_dyadic_joint_phase_sat_lp import phase_selection_cnf,complete_seed_hints


@pytest.mark.parametrize('d',[0,1])
def test_full_controller_geometry_matches_independent_modular_predicate(d):
    case=make_full_case(compile_shared_inverse_leaf(512),d,False);g=case['g']
    assert case['case']['physical_variables']==14 and g['core']==13
    assert g['matrix'].shape==(1024,92) and len(case['groups'])==256
    assert len(case['case']['reduced']['invalid_matrix'])==1024
    words=g['words'];bits=((words[:,None] >> np.arange(g['core'],dtype=np.uint64))&1).astype(np.int64)
    for phase in [(0,)*13,(1,)*13,tuple(i%2 for i in range(13))]:
        leaf=full_decoder(case,phase)
        x=leaf['left_offset']+bits @ np.asarray(leaf['left_weights'][:-1])
        y=leaf['right_offset']+bits @ np.asarray(leaf['right_weights'][:-1])
        bad=(x*y%1024!=1).astype(np.int8)
        assert np.array_equal(bad,required(case,phase))
        assert np.array_equal(bad,((x+512)*(y+512)%1024!=1).astype(np.int8))


@pytest.mark.parametrize('control',[False,True])
def test_full_controller_master_remains_within_independent_rup_bound(control):
    case=make_full_case(compile_shared_inverse_leaf(512),1,control);master=phase_selection_cnf(case)
    assert master['variables']==(3340 if control else 2316)
    assert master['variables']<=4096 and len(master['phase_variables'])==13
    # These are SAT implementation variables, not physical decoder bits.
    assert case['case']['physical_variables']==(15 if control else 14)


def test_real_seed_embedding_does_not_truncate_fractional_coefficients():
    projected=make_case(compile_shared_inverse_leaf(512),1,False)['case']
    reduced=projected['reduced']['g'];full=projected['full']['g']
    values=np.arange(reduced['matrix'].shape[1],dtype=float)/8-.25
    embedded=embed_numeric_projection(projected,values)
    states=full['states']
    rows=(projected['semantic_projection_inverse'][full['parent_rows']]*(1<<states)+
        (full['words'] >> np.uint64(full['old'])).astype(np.int64))
    assert np.any(embedded!=np.rint(embedded))
    assert np.allclose(full['matrix'] @ embedded,(reduced['matrix'] @ values)[rows],rtol=0,atol=1e-12)


@pytest.mark.parametrize('d',[0,1])
def test_every_physical_coordinate_and_actual_child_unit_are_included(d):
    case=make_all_physical_case(compile_shared_inverse_leaf(512),d,False);g=case['g']
    assert g['core']==case['case']['physical_variables']==14
    assert g['matrix'].shape==(2048,106) and len(case['groups'])==512
    assert len(case['case']['reduced']['invalid_matrix'])==2048
    bits=((g['words'][:,None] >> np.arange(g['core'],dtype=np.uint64))&1).astype(np.int64)
    for phase in [(0,)*13,(1,)*13,tuple(i%2 for i in range(13))]:
        leaf=all_physical_decoder(case,phase)
        x=leaf['left_offset']+bits @ np.asarray(leaf['left_weights'])
        y=leaf['right_offset']+bits @ np.asarray(leaf['right_weights'])
        assert len(leaf['left_weights'])==leaf['variables']==14
        assert np.array_equal((x*y%1024!=1).astype(np.int8),required(case,phase))
        assert all(np.all(y[rows]%1024==key) for key,rows in case['groups'].items())
    assert phase_selection_cnf(case)['variables']==3340


def test_all_coordinate_control_does_not_silently_raise_rup_guard():
    case=make_all_physical_case(compile_shared_inverse_leaf(512),1,True)
    assert case['g']['core']==case['case']['physical_variables']==15
    with pytest.raises(ValueError,match='RUP bound'):phase_selection_cnf(case)


def test_embedding_extra_physical_coordinate_preserves_real_energy():
    from scripts.polish_streaming_fixed_leaf import features
    width=5;values=np.arange(1+width+width*(width-1)//2,dtype=float)/8-.25
    embedded=embed_numeric_extra_coordinate(values,width)
    words=np.arange(1<<(width+1),dtype=np.uint64)
    _,sm=features(words & ((1<<width)-1),width)
    _,tm=features(words,width+1)
    assert np.any(embedded!=np.rint(embedded))
    assert np.allclose(tm @ embedded,sm @ values,rtol=0,atol=1e-12)


@pytest.mark.parametrize('multiplier',range(1,16,2))
def test_odd_digit_multiplier_uniform_arithmetic_and_actual_unit_groups(multiplier):
    for r in range(7,13):
        modulus=1<<r
        for y in range(1,modulus,2):
            x=pow(y,-1,modulus)
            for d in (0,1):
                assert repeated_digit_carry_effect(x,y,r,d,multiplier)==(((y>>1)^(y>>2)^d)&1)
                assert repeated_digit_carry_effect(x+modulus,y+modulus,r,d,multiplier)==(((y>>1)^(y>>2)^d)&1)
    parent=compile_shared_inverse_leaf(512)
    base=make_all_physical_case(parent,1,False)
    case=make_all_physical_case(parent,1,False,digit_multiplier=multiplier);g=case['g']
    assert np.array_equal(g['matrix'],base['g']['matrix'])
    assert np.array_equal(g['parent_rows'],base['g']['parent_rows'])
    assert np.array_equal(case['transition'],base['transition'])
    assert g['core']==14 and g['matrix'].shape==(2048,106)
    assert phase_selection_cnf(case)['variables']==3340
    bits=((g['words'][:,None]>>np.arange(g['core'],dtype=np.uint64))&1).astype(np.int64)
    for phase in [(0,)*13,(1,)*13,tuple(i%2 for i in range(13))]:
        leaf=all_physical_decoder(case,phase)
        x=leaf['left_offset']+bits @ np.asarray(leaf['left_weights'])
        y=leaf['right_offset']+bits @ np.asarray(leaf['right_weights'])
        assert leaf['repeated_digit_multiplier']==multiplier
        assert np.array_equal((x*y%1024!=1).astype(np.int8),required(case,phase))
        assert all(np.all(y[rows]%1024==key) for key,rows in case['groups'].items())
    if multiplier!=1:
        assert any(not np.array_equal(case['groups'][key],base['groups'][key]) for key in base['groups'])


@pytest.mark.parametrize('multiplier',[0,2,16,17,True])
def test_odd_digit_multiplier_guards_and_positive_control(multiplier):
    parent=compile_shared_inverse_leaf(512)
    with pytest.raises(ValueError,match='odd digit multiplier'):
        make_all_physical_case(parent,1,False,digit_multiplier=multiplier)
    with pytest.raises(ValueError,match='odd multiplier'):
        repeated_digit_carry_effect(1,1,8,1,multiplier)


def test_regrouping_does_not_change_the_positive_control():
    with pytest.raises(ValueError,match='unchanged positive control'):
        make_all_physical_case(compile_shared_inverse_leaf(512),1,True,digit_multiplier=3)

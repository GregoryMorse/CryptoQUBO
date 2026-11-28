import numpy as np
import pytest
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from scripts.probe_dyadic_smaller_digit_lift import make_small_digit_case,small_digit_decoder,smaller_digit_lower_carry,phase_census
from scripts.probe_dyadic_repeated_input_lift import required
from scripts.search_dyadic_joint_phase_sat_lp import phase_selection_cnf


@pytest.mark.parametrize('multiplier',[1,3,5,9,17,31])
def test_smaller_digit_domain_uses_promoted_old_invalid_rows_and_true_modular_predicate(multiplier):
    case=make_small_digit_case(compile_shared_inverse_leaf(512),multiplier=multiplier);g=case['g']
    assert g['core']==14 and g['matrix'].shape==(2048,106)
    assert case['newly_available_old512_invalid_rows']==512
    assert case['discarded_old512_valid_rows']==512
    assert len(case['case']['reduced']['invalid_matrix'])==2048
    bits=((g['words'][:,None]>>np.arange(14,dtype=np.uint64))&1).astype(np.int64)
    for phase in ((0,)*13,(1,)*13,tuple(i%2 for i in range(13))):
        leaf=small_digit_decoder(case,phase)
        x=leaf['left_offset']+bits @ np.asarray(leaf['left_weights'])
        y=leaf['right_offset']+bits @ np.asarray(leaf['right_weights'])
        assert np.array_equal((x*y%1024!=1).astype(np.int8),required(case,phase))
        assert all(np.all(y[rows]%1024==unit) for unit,rows in case['groups'].items())
        assert not leaf['all_decoded_valid_parent_representations_available']
    invalid=~case['care_semantic_mask'];x=case['shifted_care_outputs'];y=case['shifted_care_inputs']
    assert np.all(x[invalid]*y[invalid]%512!=1)
    assert np.all((x[invalid]+512)*y[invalid]%512!=1)


@pytest.mark.parametrize('r',range(8,13))
def test_uniform_small_digit_arithmetic_on_both_old_lower_carry_classes(r):
    m=1<<r
    for y in range(1,m//2,2):
        x=pow(y,-1,m//2)
        for lift in (0,m//2):
            for multiplier in (1,3,17,31):
                assert smaller_digit_lower_carry(x+lift,y,r,multiplier)==(((y>>1)^(y>>2))&1)


def test_smaller_digit_does_not_relax_the_independent_rup_guard():
    case=make_small_digit_case(compile_shared_inverse_leaf(512))
    with pytest.raises(ValueError,match='RUP bound'):phase_selection_cnf(case)


def test_finite_phase_census_reproduces_direct_arithmetic_and_has_bounded_chunks():
    case=make_small_digit_case(compile_shared_inverse_leaf(512))
    census=phase_census(case)
    # The cached standard parent has all phases available. The contextual
    # portfolio parents 7/18 have 512; those are different decoder charts.
    assert len(census['arithmetic_admissible_phases'])==8192
    for word in census['arithmetic_admissible_phases'][:10]:
        phase=tuple((word>>i)&1 for i in range(13));rhs=required(case,phase)
        assert all(np.any(rhs[rows]==0) for rows in case['groups'].values())
    with pytest.raises(ValueError):phase_census(case,chunk=257)


def test_both_new_digit_high_lifts_have_correct_distinct_upper_carries():
    parent=compile_shared_inverse_leaf(512)
    a=make_small_digit_case(parent,d=0);b=make_small_digit_case(parent,d=1)
    assert np.array_equal(a['g']['words'],b['g']['words'])
    assert np.array_equal(a['g']['matrix'],b['g']['matrix'])
    assert np.array_equal(a['transition']^b['transition'],
        ((a['g']['words']>>np.uint64(12))&1).astype(np.int8))
    assert len(phase_census(a)['arithmetic_admissible_phases'])==8192

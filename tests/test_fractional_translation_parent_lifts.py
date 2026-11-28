import numpy as np
import pytest
import json
from pathlib import Path
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.scan_fractional_translation_parent_lifts import invert_odd_matrix,interpolation,translated_parent
from tests.test_conditional_promoted_carry import known_record
from scripts.compile_conditional_promoted_carry import compile_record,verify_direct_gate_sum


def test_odd_modular_inverse_exact_and_nonunit_minor_rejected():
    A=np.asarray([[1,1,0],[0,1,1],[1,1,1]],dtype=np.int64)
    B=invert_odd_matrix(A,128);assert np.all(A@B%128==np.eye(3,dtype=np.int64))
    with pytest.raises(ValueError):invert_odd_matrix(np.asarray([[2,0],[0,1]]),128)


def test_fractional_translation_reconstructs_identity_and_known_high_orbit_shift():
    source=compile_shared_inverse_leaf(128);base=audited_active_core(source);system=interpolation(base)
    same,_,proof=translated_parent(source,base,0,system)
    assert same['right_weights']==source['right_weights']
    assert same['right_offset']==source['right_offset'] and same['coefficients']==source['coefficients']
    C=128//8;new,child,proof=translated_parent(source,base,C,system)
    assert new['left_offset']==(source['left_offset']+C)%128
    assert new['right_offset']==(source['right_offset']-C)%128
    assert new['right_weights']==source['right_weights']
    assert new['coefficients']==source['coefficients']
    assert proof['all_source_zero_high_orbit_pairs_checked']==64
    checked=audited_active_core(new)
    assert checked['selected']==base['selected']
    with pytest.raises(ValueError):translated_parent(source,base,1,system)


def test_direct_gate_factorization_is_checked_not_trusted_and_keeps_parent_multiplier_one():
    record=known_record();record['nonnegative_gate_sum']=[dict(kind='majority',inputs=(0,1,4))]
    result=compile_record(record,exact_local_minimum=True)
    assert result['parent_penalty_multiplier']==1
    assert result['integer_cell']['direct_gate_sum_certificate']['global_nonnegativity_proved']
    record['integer_cell']['coefficients']=list(record['integer_cell']['coefficients'])
    record['integer_cell']['coefficients'][-1]+=1
    with pytest.raises(ValueError):compile_record(record,exact_local_minimum=True)
    with pytest.raises(ValueError,match='differs coefficientwise'):
        verify_direct_gate_sum(record['integer_cell']['coefficients'],5,1,record['nonnegative_gate_sum'])


def test_actual37_variable_constructed_parent_is_reaudited_with21_active_coordinates():
    root=Path(__file__).resolve().parents[1]
    data=json.loads((root/'research_results/compact_campaign_20261001/round553/parent2048.json').read_text())
    record=next(x for x in data['constructed_lifts'] if x['C']==0)['cell']
    built=compile_record(record,exact_local_minimum=True)
    assert built['disjoint_leaf']['existing_variables']==37
    base=audited_active_core(built['shared_leaf'])
    assert base['width']==21 and len(base['selected'])==256
    assert base['independent_active_cube_audit']['complete_source_unit_pairs_by_exact_orbit']==2048

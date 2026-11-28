from copy import deepcopy
import pytest
from scripts.audit_decoder_unimodularity import bareiss_determinant,certificate,verify
from scripts.search_counted_half_state_merges import contracted_case


@pytest.mark.parametrize('matrix,expected',[([[0,1],[1,0]],-1),([[1,1],[1,1]],0),([[2,0],[0,3]],6)])
def test_independent_fraction_free_determinant(matrix,expected):
    assert bareiss_determinant(matrix)==expected


def test_actual4096_decoder_interpolation_is_exact_but_not_a_QUBO_compiler():
    case=contracted_case();record=certificate(case)
    assert record['minor_determinant']==-1
    assert record['reconstructed_left_weights']==list(case['left_weights'])
    assert record['reconstructed_left_offset']==case['left_offset']
    assert verify(record)['all_source_inverse_witnesses_verified']==256
    assert not record['quadratic_separator_generated'] and not record['state_functions_generated']
    bad=deepcopy(record);bad['integer_inverse'][0][0]+=1
    with pytest.raises(ValueError):verify(bad)
    bad=deepcopy(record);bad['minor_words'][0]=1
    with pytest.raises(ValueError):verify(bad)

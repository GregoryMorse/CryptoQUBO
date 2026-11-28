import numpy as np
import pytest
from compiler.rational_boolean_coordinates import enumerate_forms,enumerate_wide_forms,project_wide_numerator
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart,canonical_lineage_chart


def test_explicit_wide_minor_profile_does_not_raise_the_old_census_guard():
    B=np.vstack((np.zeros((1,19),dtype=np.int64),np.eye(19,dtype=np.int64)))
    with pytest.raises(ValueError):enumerate_forms(B,maximum_roots=8)
    result=enumerate_wide_forms(B,maximum_roots=8)
    assert result['native_variables']==19 and len(result['forms'])==8 and result['complete']is False


def test_intermediate_decoder_charts_carry_no_fake_energy_certificate():
    parent=dict(modulus=7,target=1,variables=3,auxiliary_bits=0,left_offset=0,right_offset=0,
        left_weights=[1,1,2],right_weights=[1,1,2],mapped_source_zero_words=[0,1,2,4,5,6],
        arithmetic_only_NOT_a_QUBO=True)
    proposals=project_wide_numerator(parent,parent['mapped_source_zero_words'],dict(numerator=[0,1,1,0],denominator=1))
    assert proposals and all(p['source_is_arithmetic_only']for p in proposals)
    assert all('source_arithmetic_fingerprint'in p and'source_fingerprint'not in p for p in proposals)
    parent['coefficients']=[0]*7
    with pytest.raises(ValueError):project_wide_numerator(parent,parent['mapped_source_zero_words'],dict(numerator=[0,1,1,0],denominator=1))


def test_large_canonical_chart_is_an_explicit_arithmetic_only_profile():
    proposal=dict(modulus=3,proposed_variables=19,left_offset=1,right_offset=1,
        left_weights=[1]*19,right_weights=[1]*19,mapped_source_zero_words=[0,1])
    with pytest.raises(ValueError):canonical_medium_chart(proposal)
    result=canonical_lineage_chart(proposal)
    assert result['variables']==19 and result['arithmetic_only_NOT_a_QUBO']is True
    assert 'coefficients'not in result

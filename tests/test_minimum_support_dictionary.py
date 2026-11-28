import gurobipy as gp
import pytest
from scripts.propose_minimum_support_dictionary import proposals
from scripts.probe_small_NAE_merge_charts import canonical_chart,cube


@pytest.mark.parametrize('parent,maximum_variables,units',[
    (dict(modulus=3,target=1,variables=3,auxiliary_bits=0,left_offset=0,right_offset=0,
        left_weights=[1,1,1],right_weights=[1,1,1],coefficients=[-1,-1,-1,1,1,1,1]),1,{1,2}),
    (dict(modulus=8,target=1,variables=3,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[2,4,4],right_weights=[2,4,4],coefficients=[0]*7),2,{1,3,5,7})])
def test_support_MIP_preserves_exact_field_or_ring_unit_readouts(parent,maximum_variables,units):
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        found,report=proposals(parent,env,seconds=2,maximum=4)
    assert found and report['all_source_module_dictionary_columns_included']
    assert min(p['proposed_variables']for p in found)<=maximum_variables
    for proposal in found:
        chart=canonical_chart(proposal);_,_,X,valid=cube(chart)
        assert all(valid[w]for w in chart['mapped_source_zero_words'])
        assert {int(X[w])for w in chart['mapped_source_zero_words']}==units
        assert proposal['separator_constructed']is False

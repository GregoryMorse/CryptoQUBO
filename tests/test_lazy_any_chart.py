import numpy as np
import pytest
from compiler.lazy_any_chart import conflict_clause
from scripts.polish_streaming_fixed_leaf import features
from scripts.search_dyadic_sat_lp_any import selection_cnf


def test_medium154_feature_exact_ray_replay_keeps_literal_original_row_binding():
    _,small=features(range(16),4);F=np.column_stack((small,np.zeros((16,154-small.shape[1]),dtype=np.int8)))
    even=[w for w in range(16) if not w.bit_count()%2];odd=[w for w in range(16) if w.bit_count()%2]
    bounds=np.asarray([w.bit_count()%2 for w in range(16)],dtype=np.int8)
    proof=dict(gap_rows=odd,gap_weights=[1]*8,zero_rows=even,zero_weights=[-1]*8)
    variables,_=selection_cnf([[w] for w in even])
    assert len(conflict_clause(F,bounds,proof,variables))==8
    with pytest.raises(ValueError):conflict_clause(F,bounds,proof,{})
    bad=dict(proof,gap_weights=[2]+[1]*7)
    with pytest.raises(ValueError):conflict_clause(F,bounds,bad,variables)


@pytest.mark.parametrize('exact_vertex',[False,True])
def test_any_master_forwards_the_explicit_integer_vertex_recovery_option(monkeypatch,exact_vertex):
    import compiler.lazy_any_chart as module
    observed=[]
    def fixed(chart,environment,**kwargs):
        observed.append((kwargs['exact_vertex'],kwargs['active_row_limit']))
        # This is a master-plumbing test, not a certificate/energy test.
        return dict(status='mock',seconds=0,final_LP_rows=2,iterations=[],candidate={'mock_only':True})
    monkeypatch.setattr(module,'fixed_section',fixed)
    chart=dict(modulus=3,target=1,variables=1,auxiliary_bits=0,left_offset=1,right_offset=1,
               left_weights=[1],right_weights=[1],mapped_source_zero_words=[0,1])
    result=module.solve_chart(chart,None,seconds=1,exact_vertex=exact_vertex,active_row_limit=16384,max_iterations=128)
    assert observed==[(exact_vertex,16384)]
    assert result['maximum_master_iterations']==128 and result['maximum_active_LP_rows']==16384
    assert result['candidate']=={'mock_only':True}

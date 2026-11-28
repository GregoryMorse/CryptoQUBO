import json
from pathlib import Path
import numpy as np
import pytest
from scripts.compile_conditional_promoted_carry import exact_sparse_quadratic_minimum,compile_record
from scripts.synthesize_promoted_carry_relation_cell import audit_sparse_conditional_cell
from scripts.polish_streaming_fixed_leaf import features
from tests.test_conditional_promoted_carry import known_record


def test_nonselected_parent_patterns_need_not_be_zeros_but_still_have_wrong_gap():
    q=(2,0,1,0,-2,0,0) # (z-a)^2+a,care t=a
    assert audit_sparse_conditional_cell(2,1,q,((0,0),(3,1))) is None
    cell=audit_sparse_conditional_cell(2,1,q,((0,0),(3,1)),required_zero_patterns=(0,))
    assert cell and cell['zero_output_words_by_live_pattern'][3]==()
    assert not cell['every_parent_pattern_required_zero']


def test_exact_bounded_half_cube_minimum_matches_complete_small_feature_matrices():
    rng=np.random.default_rng(522)
    for n in range(2,9):
        q=tuple(map(int,rng.integers(-4,5,n*(n+1)//2+1)))
        _,F=features(np.arange(1<<n,dtype=np.uint64),n)
        audit=exact_sparse_quadratic_minimum(q,n)
        assert audit['minimum']==int((F.astype(np.int64)@np.asarray(q,dtype=np.int64)).min())
        assert not audit['complete_feature_matrix_allocated']


def test_empty_required_zero_metadata_cannot_bypass_actual_unit_coverage():
    data=known_record();live=data.pop('live_pattern_mask');f=data.pop('parity_table')
    data['parity_by_live_pattern']=[(p,f>>p&1) for p in range(32) if live>>p&1]
    data['required_zero_patterns']=[]
    q=[0]*len(data['integer_cell']['coefficients']);q[-1]=1;data['integer_cell']['coefficients']=q
    with pytest.raises(ValueError,match='omits a unit inverse pair'):compile_record(data)


def test_small_control_parent_multiplier_is_not_inflated_by_termwise_bound():
    root=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001/round516/parent128.json'
    data=json.loads(root.read_text());built=compile_record(data['cell'],exact_local_minimum=True)
    assert built['parent_penalty_multiplier']==1
    assert data['compiled']['parent_penalty_multiplier']==10
    assert built['disjoint_leaf']['existing_variables']==19
    assert built['disjoint_leaf']['verification']['all_zero_words']==data['compiled']['disjoint_leaf']['verification']['all_zero_words']

import pytest
from scripts.search_supported_offset_inverse_leaf import support_columns
from scripts.search_offset_routed_inverse_leaf import offset_geometry
from scripts.search_frontier_supported_inverse_leaf import complete_integer_audit,checkpoint_words


def test_frontier_support_requires_opt_in_and_preserves_the_verified_seed():
    case=offset_geometry(4096,frontier=True)
    with pytest.raises(ValueError):support_columns(case,'source-two-hop')
    first=support_columns(case,'source',frontier=True)
    second=support_columns(case,'source-two-hop',frontier=True)
    assert set(first)<=set(second) and len(second)<len(case['seed'])
    assert set(range(30))<=set(first) and len(case['seed'])==466
    assert all(not v or i in first for i,v in enumerate(case['seed']))


def test_partial_or_numeric_oracle_outputs_cannot_certify_any_candidate():
    good=dict(status='verified',integer_arithmetic=True,assignments=1<<30)
    assert complete_integer_audit(good,30)
    assert not complete_integer_audit(dict(good,integer_arithmetic=False),30)
    assert not complete_integer_audit(dict(good,assignments=1<<29),30)
    assert not complete_integer_audit(dict(good,status='violated'),30)
    assert not complete_integer_audit(dict(good,complete_cube_scanned=False),30)


def test_cut_resume_requires_actual_words_and_matching_geometry():
    case=dict(modulus=4096,width=30,seed=(0,1))
    source=dict(modulus=4096,seed_core_coefficients=(0,1),master_words=[0,5,1<<29])
    assert checkpoint_words(case,source)=={0,5,1<<29}
    with pytest.raises(ValueError):checkpoint_words(case,dict(source,modulus=2048))
    with pytest.raises(ValueError):checkpoint_words(case,dict(source,master_words=[.5]))
    with pytest.raises(ValueError):checkpoint_words(case,dict(source,master_words=[1<<30]))
    with pytest.raises(ValueError):checkpoint_words(case,dict(modulus=4096,seed_core_coefficients=(0,1),master_rows=40000))

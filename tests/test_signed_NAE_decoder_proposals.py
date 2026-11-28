import numpy as np
import pytest
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from sat_qubo.ternary_unit_chart import free_signed_unit9_leaf
from scripts.propose_signed_NAE_decoder_merges import proposals_for_parent
from scripts.probe_small_NAE_merge_charts import canonical_chart,cube
from tests.shared_inverse_ancestor_fixtures import ancestor17_Q2_10_variables


def test_known_17_parent_produces_three_exact_nine_coordinate_charts():
    parent=ancestor17_Q2_10_variables()
    proposals=proposals_for_parent(parent)
    assert len(proposals)==3
    for p in proposals:
        assert p['proposed_variables']==9 and p['semantic_pairs_preserved']==16
        assert p['separator_constructed']is False and p['quadraticity_NOT_assumed']
        chart=canonical_chart(p);_bits,_F,X,valid=cube(chart)
        care=p['mapped_source_zero_words']
        assert len(care)==16
        assert np.all(valid[chart['mapped_source_zero_words']])
        assert len(set(X[chart['mapped_source_zero_words']]))==16


def test_free_9_chart_cannot_be_projected_below_information_bound():
    assert proposals_for_parent(free_signed_unit9_leaf())==[]


def test_generator_rejects_unbounded_dense_parent_width():
    parent=dict(free_signed_unit9_leaf(),variables=15)
    with pytest.raises(ValueError,match='bounded'):proposals_for_parent(parent)

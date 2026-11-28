import pytest
from scripts.probe_signed_trit_state_basis_compaction import basis_candidates,table,verify


def test_known_state_Boolean_basis_is_exhausted_up_to_NOT_and_swap():
    candidates,enumeration=basis_candidates()
    assert enumeration['known_state_basis_rank']==9
    assert enumeration['all_Boolean_columns_in_known_state_span']==162
    assert enumeration['Boolean_columns_up_to_NOT']==81
    assert enumeration['output_pairs_up_to_NOT_and_swap']==132
    masks=[tuple(c['output_truth_masks'])for c in candidates]
    assert len(set(masks))==132
    for candidate in candidates:
        bits,F,valid=table(candidate)
        assert bits.shape==(128,7)and F.shape==(128,29)
        assert len(candidate['required_zero_words'])==18
        assert valid[candidate['required_zero_words']].all()


def test_bad_seven_port_separator_does_not_pass_the_product_oracle():
    candidates,_=basis_candidates()
    with pytest.raises(ValueError):verify(candidates[0],(0,)*29)

import numpy as np
import pytest
from scripts.search_aggregate_inverse_radix import (
    aggregate_case,known_small_source,signed_majority_polynomial,duplicated_counter_control,
)
from scripts.search_free_parent_semantic_cell import energy_grid,exact_audit
from scripts.polish_streaming_fixed_leaf import features


@pytest.mark.parametrize('r',range(7,13))
@pytest.mark.parametrize('extras',[(),(1,),(1,3)])
def test_whole_residual_alphabet_covers_every_unit_and_every_representation(r,extras):
    case=aggregate_case(r,extras)
    assert set(map(int,case['labels']))==set(range(1<<(r-6)))
    assert np.all(case['valid'].sum(axis=1)==1<<len(extras))
    assert np.all(case['domain_energy'][case['valid']]==0)
    assert case['legacy_variables']==3*r-6+len(extras)
    assert case['coverage']['unit_inverse_pairs']==1<<(r-1)


@pytest.mark.parametrize('mask',range(8))
def test_signed_majority_factor_is_nonnegative_on_all_boolean_words(mask):
    _,a=features(np.arange(16,dtype=np.uint64),4)
    q=signed_majority_polynomial(4,(0,1,2),3,mask)
    bits=((np.arange(16)[:,None]>>np.arange(4))&1)
    truth=np.sum(bits[:,:3]^np.asarray([(mask>>i)&1 for i in range(3)]),axis=1)>=2
    energy=a@np.asarray(q)
    assert np.all(energy>=0) and np.array_equal(energy==0,bits[:,3]==truth)


@pytest.mark.parametrize('r,extras',[(7,()),(8,()),(9,(4,)),(10,(4,8))])
def test_known_small_sources_are_whole_semantic_positive_controls(r,extras):
    case=aggregate_case(r,extras);q=known_small_source(case)
    assert q is not None
    audit=exact_audit(case,q)
    assert audit['covered_parent_rows']==1<<(r-4)


def test_redundant_counter_positive_control_and_nonzero_weight_guard():
    case=duplicated_counter_control();audit=exact_audit(case,case['known_coefficients'])
    assert audit['covered_parent_rows']==8 and case['valid'].sum()>8
    with pytest.raises(ValueError):aggregate_case(9,(8,))


@pytest.mark.parametrize('offset',range(4))
def test_affine_residual_offsets_do_not_change_unit_coverage(offset):
    case=aggregate_case(10,(4,),offset)
    assert case['left_offset']==1+64*offset
    assert np.all(case['domain_energy'][case['valid']]==0)

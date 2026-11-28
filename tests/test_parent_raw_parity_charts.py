"""Two affine residue decoders and complete coverage under raw parity charts."""
import itertools
import numpy as np
import pytest
from scripts.scan_affine_parent_state_lifts import parent_seed
from scripts.search_parent_raw_parity_charts import frame,candidate,semantic_case,sets_to_try
from scripts.search_free_parent_semantic_cell import energy_grid
from scripts.search_aggregate_inverse_radix import signed_majority_polynomial


@pytest.mark.parametrize('r,chart',[(7,()),(7,(0,0)),(7,(0,2)),(8,(1,1)),
                                   (9,(3,0)),(10,(5,2)),(11,(0,0)),(11,(7,1))])
def test_complete_unit_coverage_with_both_decoders_rewritten(r,chart):
    parent,_,audit=parent_seed(r);f=frame(parent,audit,chart)
    for mask in (0,(1<<parent['s'])-1):
        decoders,selection,zeros,rhs=candidate(f,mask)
        case=semantic_case(f,decoders,selection)
        assert not rhs[zeros].any()
        assert case['coverage']['unit_inverse_pairs']==1<<r
        assert np.all(case['valid'][np.arange(len(selection)),selection])
        assert not energy_grid(case,np.asarray(f['domain_coefficients']))[np.arange(len(selection)),selection].any()
        if chart:assert any(case['right'][case['p']+3:])


def test_raw_parity_majority_identity_is_an_exact_zero_aux_signed_majority():
    for a,b,d in itertools.product((0,1),repeat=3):
        c=int(a+b+d>=2);t=(a+b+d)%2
        assert a==t-b-d+2*c
        assert c==int((1-t)+b+d>=2)
    q=signed_majority_polynomial(4,(0,1,2),3,1)
    from scripts.polish_streaming_fixed_leaf import features
    bits,matrix=features(np.arange(16),4)
    energy=matrix@np.asarray(q)
    assert np.all(energy>=0)
    assert np.array_equal(energy==0,bits[:,3]==((1-bits[:,0]+bits[:,1]+bits[:,2])>=2))


def test_raw_chart_enumeration_excludes_nested_non_bijective_rewrites():
    parent,_,_=parent_seed(11)
    assert len(sets_to_try(parent,'raw_parity'))==24
    assert all(c<8 for c,_ in sets_to_try(parent,'raw_parity'))
    _,_,audit=parent_seed(11)
    with pytest.raises(ValueError):frame(parent,audit,(8,0))

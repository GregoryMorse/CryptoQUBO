"""Exact coordinate identities and coverage before server-only LP scans."""
import itertools
import numpy as np
import pytest
from scripts.scan_affine_parent_state_lifts import parent_seed
from scripts.search_parent_sum_coordinate_lifts import frame,candidate,semantic_case,reconstruction,sets_to_try


@pytest.mark.parametrize('r,mutable',[(7,()),(7,(0,)),(8,(0,1)),(9,(2,3)),
                                   (10,(2,4)),(11,(0,8)),(11,(4,6))])
def test_exact_sum_coordinates_cover_every_unit(r,mutable):
    parent,_,audit=parent_seed(r);f=frame(parent,audit,mutable)
    for mask in (0,(1<<parent['s'])-1):
        point=candidate(f,mask)
        assert point is not None
        left,selection,zeros,rhs=point
        case=semantic_case(f,left,selection)
        assert np.all(case['valid'][np.arange(1<<case['p']),selection])
        assert not rhs[zeros].any()
        assert case['coverage']['unit_inverse_pairs']==1<<r
        assert all(left[case['p']+3:])
        new_words=np.column_stack((case['raw_bits'],case['state_bits'][selection]))
        old_words=new_words@f['reconstruction_matrix'].T
        assert not (old_words%f['reconstruction_denominator']).any()
        old_words//=f['reconstruction_denominator']
        assert np.array_equal(old_words[:,case['p']:case['p']+parent['s']],
                              parent['state_bits'][f['old_codes']])


def test_nested_majority_recoding_uses_quarter_coefficients():
    parent,_,audit=parent_seed(11);f=frame(parent,audit,(0,8))
    assert f['reconstruction_denominator']==4
    assert 0 in f['released'] and 8 in f['released']
    assert 0 not in f['retained'] and 8 not in f['retained']


def test_releasing_input_coordinate_also_releases_dependent_gate():
    parent,_,audit=parent_seed(11);f=frame(parent,audit,(0,))
    assert set(f['released'])=={0,8}
    assert 8 not in f['retained']


def test_coordinate_validation_and_candidate_count():
    parent,_,_=parent_seed(9)
    assert len(sets_to_try(parent,'single_pair'))==10
    for invalid in ((0,0),(-1,),(4,)):
        with pytest.raises(ValueError):reconstruction(parent,invalid)


def test_integer_decoder_identity_on_every_old_chart_not_only_inverse_zeros():
    parent,_,_=parent_seed(11);matrix,D,mapping=reconstruction(parent,(0,8))
    p=parent['p']+1;k=parent['s'];n=p+k+1
    for word in range(1<<parent['p']):
        old=np.zeros(n,dtype=np.int64)
        old[:parent['p']]=[(word>>i)&1 for i in range(parent['p'])]
        from sat_qubo.dyadic_terminal_fold_qubo import PARENT_GATES
        for source,column in mapping.items():
            inputs=[old[node if node<8 else p+mapping[node-8]] for node in PARENT_GATES[source]]
            old[p+column]=sum(inputs)>=2
        new=old.copy()
        for source,column in mapping.items():
            if column not in (0,8):continue
            inputs=[old[node if node<8 else p+mapping[node-8]] for node in PARENT_GATES[source]]
            new[p+column]=sum(inputs)-2*old[p+column]
        assert np.array_equal(matrix@new,D*old)

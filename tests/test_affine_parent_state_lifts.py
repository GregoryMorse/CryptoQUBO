import numpy as np
import pytest
from scripts.scan_affine_parent_state_lifts import parent_seed,lift_frame,lifted_geometry
from scripts.search_aggregate_inverse_radix import known_small_source
from scripts.search_free_parent_semantic_cell import energy_grid,exact_audit


@pytest.mark.parametrize('r',[7,8,9,10,11])
def test_parent_source_has_complete_integer_cube_and_unit_coverage(r):
    parent,q,audit=parent_seed(r)
    assert audit['covered_parent_rows']==1<<(r-4)
    frame=lift_frame(parent,q,audit)
    assert frame['candidate_count']==1<<parent['s']
    assert len(frame['words'])==4*len(audit['zero_words'])


@pytest.mark.parametrize('r',[7,8,9,10,11])
def test_high_bit_lift_determines_a_correct_state_for_every_parent_zero(r):
    parent,q,audit=parent_seed(r);frame=lift_frame(parent,q,audit)
    for mask in (0,frame['candidate_count']-1):
        case,correct=lifted_geometry(parent,frame,mask)
        assert correct.sum()*2==len(correct)
        assert set(map(int,case['labels']))==set(range(1<<(r+1-6)))
        assert case['physical_variables']==r+parent['s']+1
        assert np.all(case['valid'][np.arange(1<<case['p']),case['initial']])


def test_128_to_256_known_majority_lift_passes_the_conditional_model():
    parent,q,audit=parent_seed(7);frame=lift_frame(parent,q,audit)
    case,correct=lifted_geometry(parent,frame,1)
    assert case['radix_units']==(3,2)
    child=known_small_source(case)
    assert child is not None
    exact_audit(case,child)
    _,matrix=__import__('scripts.polish_streaming_fixed_leaf',fromlist=['features']).features(frame['words'],case['n'])
    energies=matrix@np.asarray(child)
    assert np.all(energies[correct]==0) and np.all(energies[~correct]>=1)


def test_cube_guard_rejects_unbounded_scan():
    with pytest.raises(ValueError):parent_seed(12)

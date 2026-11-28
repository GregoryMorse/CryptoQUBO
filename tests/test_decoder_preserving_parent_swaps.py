import numpy as np
import pytest
from scripts.search_decoder_preserving_parent_swaps import (
    duplicate_pairs,frame,trigger_masks,exchanged_codes,candidate,semantic_case,
)
from scripts.scan_affine_parent_state_lifts import parent_seed
from scripts.search_aggregate_inverse_radix import known_small_source
from scripts.search_free_parent_semantic_cell import exact_audit


@pytest.mark.parametrize('r,pair',[(9,(2,3)),(10,(2,4)),(10,(3,5)),(11,(4,6)),(11,(4,8)),(11,(6,8))])
def test_controlled_swaps_preserve_exact_sum_and_release_both_old_meanings(r,pair):
    parent,q,audit=parent_seed(r);assert pair in duplicate_pairs(parent)
    f=frame(parent,audit,pair)
    assert set(pair)<=set(f['released'])
    assert not set(pair)&set(f['retained'])
    assert len(f['words'])==8*(1<<f['case']['p'])
    for _,trigger in trigger_masks(f,'xor_raw'):
        changed=exchanged_codes(f,trigger)
        for mask in (0,(1<<parent['s'])-1):
            weights,selection,rows,rhs=candidate(f,changed,mask)
            case=semantic_case(f,weights,selection)
            assert np.all(case['valid'][np.arange(len(selection)),selection])
            assert np.all(rhs[rows]==0)


def test_unexchanged128_to256_control_matches_the_existing_full_integer_source():
    parent,q,audit=parent_seed(7);f=frame(parent,audit,())
    name,trigger=trigger_masks(f,'new_raw')[0]
    weights,selection,rows,rhs=candidate(f,exchanged_codes(f,trigger),1)
    case=semantic_case(f,weights,selection);known=known_small_source(case)
    assert known is not None and name=='identity_control'
    audit=exact_audit(case,known)
    energies=f['matrix']@np.asarray(known)
    assert np.all(energies>=rhs) and np.all(energies[rows]==0)
    assert audit['covered_parent_rows']==16


def test_unequal_weight_exchange_is_rejected():
    parent,q,audit=parent_seed(9)
    with pytest.raises(ValueError,match='equal decoder weights'):frame(parent,audit,(0,1))

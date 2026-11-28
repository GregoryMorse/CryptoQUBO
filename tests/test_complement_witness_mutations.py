import pytest
from compiler.complement_witness_mutations import orbit_mutations


def fixture():
    # The third wire is deliberately a decoder-free test coordinate. This
    # tests paired witness bookkeeping, not a zero-auxiliary catalog claim.
    return dict(modulus=5,target=1,variables=3,auxiliary_bits=1,left_offset=1,right_offset=1,
        left_weights=[1,2,0],right_weights=[2,1,0],coefficients=[0,1,1,0,0,-2,0],
        verification=dict(all_zero_words=[0,1,6,7]))


def test_pair_move_preserves_every_unit_and_changes_both_complement_witnesses():
    point=fixture();result=orbit_mutations(point)
    assert result['source_unit_orbits']==2 and len(result['mutations'])==2
    for move in result['mutations']:
        assert move['new_words'][0]^move['new_words'][1]==7
        assert move['old_words'][0]^move['old_words'][1]==7
        pairs=set()
        for w in move['care_words']:
            a,b=[(point[s+'_offset']+sum(v*(w>>i&1)for i,v in enumerate(point[s+'_weights'])))%5 for s in('left','right')]
            pairs.add((a,b))
        assert pairs=={(1,1),(2,3),(3,2),(4,4)}
        assert len(set(move['care_words'])^set(result['base_care_words']))==4


def test_unproved_complement_transport_is_not_assumed_for_general_affine_radices():
    point=fixture();point['left_offset']=0
    with pytest.raises(ValueError):orbit_mutations(point)

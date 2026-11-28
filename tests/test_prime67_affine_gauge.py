from scripts.publish_prime67_affine_gauge import exhaustive_gauges
from sat_qubo.shared_inverse_leaf import complement_shared_leaf, shared_leaf_rank


def test_integer_census_matches_direct_substitution_with_offsets_and_radix_tie():
    q = dict(modulus=7,target=1,variables=4,auxiliary_bits=0,coefficients=(
        3,5,-1,1, 2,-1,-5,-4,3,-6, 4
    ),left_offset=3,right_offset=1,left_weights=(2,4,0,0),right_weights=(0,0,3,1))
    changed, _ = exhaustive_gauges(q)
    expected = min((complement_shared_leaf(q,w) for w in range(16)),
                   key=lambda t: (*shared_leaf_rank(t), t['selected_complement_gauge_word']))
    assert changed['coefficients'] == expected['coefficients']
    assert changed['left_offset'] == expected['left_offset']
    assert changed['right_offset'] == expected['right_offset']
    assert changed['selected_complement_gauge_word'] == expected['selected_complement_gauge_word']

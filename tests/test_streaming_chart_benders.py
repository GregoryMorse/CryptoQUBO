import numpy as np
import pytest
from scripts.probe_streaming_chart_benders import decoder_groups,shared_necessary_rows,farkas_support_rows
from scripts.search_lifted_square_energy_descent import state_table


def decoder(p,weights):
    return dict(format='cryptoqubo.free-radix-decoder.v1',modulus=p,target=1,
                left_basis=weights,right_basis=weights)


def test_streamed_groups_exactly_match_the_dense_true_relation():
    payload = decoder(9,[8,1,6,3])
    p,target,l,r,x,y,groups = decoder_groups(payload)
    _bits,_matrix,_margins,dense = state_table(p,l,r,0,'product',target)
    assert sorted(tuple(sorted(g)) for g in groups.values()) == sorted(tuple(sorted(g)) for g in dense)
    half = decoder_groups(payload,True)[-1]
    assert len(half)*2 == len(groups)
    rows = shared_necessary_rows(half,8,True)
    assert max(rows) < 128 and all(np.any(_margins == 1) for _g in half)


def test_243_groups_use_twenty_real_radix_ports_not_a_full_feature_cube():
    payload = decoder(243,[242,1,240,3,234,9,216,27,162,81])
    p,t,l,r,x,y,groups = decoder_groups(payload,True)
    assert p == 243 and len(l)+len(r) == 20 and len(groups) == 81
    assert len(x) == len(y) == 1024 and sum(map(len,groups.values())) < 100000
    assert len(shared_necessary_rows(groups,20,True)) < 24000


def test_incomplete_or_nonfunctional_decoders_are_rejected():
    with pytest.raises(ValueError,match='every residue'):
        decoder_groups(decoder(9,[1,2]))
    with pytest.raises(ValueError,match='unsupported'):
        decoder_groups(decoder(3,[1,2,3]))


def test_exact_farkas_row_labels_preserve_inequality_zero_and_field_coordinates():
    proof = dict(weights=[[0,-1],[2,-2],[3,1],[6,-3]])
    rows = farkas_support_rows(proof,[0,1,2],[3,4],3)
    assert [(r['kind'],r.get('word',r.get('field')),r['multiplier']) for r in rows] == [
        ('cube_inequality',0,-1),('cube_inequality',2,-2),
        ('selected_zero_equality',3,1),('zero_Ising_field_equality',1,-3)]

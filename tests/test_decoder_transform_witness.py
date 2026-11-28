import copy
import json

import pytest

from compiler.affine_decoder_equivalence import (
    canonical_decoder_geometry,canonical_decoder_witness,apply_decoder_transform)
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


@pytest.mark.parametrize('modulus',[2,9,13,37,128])
def test_constructed_decoder_gauge_matches_exact_canonical_geometry(modulus):
    chart=compile_shared_inverse_leaf(modulus);witness=canonical_decoder_witness(chart)
    assert apply_decoder_transform(chart,witness)==json.loads(json.dumps(canonical_decoder_geometry(chart)))


def test_order_two_NOT_witness_replays_every_cube_word():
    chart=dict(modulus=8,target=1,variables=3,left_offset=4,right_offset=5,
               left_weights=[4,0,4],right_weights=[0,4,4])
    witness=canonical_decoder_witness(chart);geometry=apply_decoder_transform(chart,witness)
    a,b,columns=geometry[3];m=chart['modulus'];u=witness['unit']
    for word in range(8):
        old=sum((((word>>j)&1)^((witness['complement_mask']>>i)&1))<<i
                for j,i in enumerate(witness['new_to_old']))
        x=(chart['left_offset']+sum(v for i,v in enumerate(chart['left_weights'])if old>>i&1))%m
        y=(chart['right_offset']+sum(v for i,v in enumerate(chart['right_weights'])if old>>i&1))%m
        if witness['swap']:x,y=y,x
        assert (a+sum(v[0]for j,v in enumerate(columns)if word>>j&1))%m==u*x%m
        assert (b+sum(v[1]for j,v in enumerate(columns)if word>>j&1))%m==pow(u,-1,m)*y%m
    bad=copy.deepcopy(witness);bad['unit']=2
    with pytest.raises(ValueError,match='gauge'):apply_decoder_transform(chart,bad)
    bad=copy.deepcopy(witness);bad['new_to_old']=[0,0,0]
    with pytest.raises(ValueError,match='gauge'):apply_decoder_transform(chart,bad)

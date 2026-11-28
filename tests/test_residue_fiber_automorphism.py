from itertools import product
import pytest
from sat_qubo.residue_fiber_automorphism import rechart_decoders,transform_word


@pytest.mark.parametrize('mode,targets,modulus,weights',[
    ('paired-flip',(1,2),16,(3,8,8,1,1)),
    ('swap',(1,2),43,(3,7,7,1,1)),
    ('shear',(1,),16,(3,8,4,1,1))])
def test_local_uniform_involutions_preserve_complete_residue_interfaces(mode,targets,modulus,weights):
    case=dict(width=5,modulus=modulus,left_offset=1,right_offset=3,
        left_weights=weights,right_weights=(0,0,0,0,1),selected=tuple(range(32)))
    config=dict(mode=mode,control=0,targets=targets);changed=rechart_decoders(case,config)
    assert len(set(changed['selected']))==32
    for word in range(32):
        mapped=transform_word(word,config,5)
        assert transform_word(mapped,config,5)==word
        for side in ('left','right'):
            a=(case[side+'_offset']+sum(v*(word>>i&1) for i,v in enumerate(case[side+'_weights'])))%modulus
            b=(changed[side+'_offset']+sum(v*(mapped>>i&1) for i,v in enumerate(changed[side+'_weights'])))%modulus
            assert a==b
    if mode!='shear':assert changed['left_weights']==case['left_weights']
    else:assert changed['left_weights'][0]==11
    assert changed['reference_seed_not_verified_for_recharted_teacher']


def test_non_order_two_columns_hidden_auxiliaries_and_offset_mutations_are_rejected():
    case=dict(width=5,modulus=16,left_offset=0,right_offset=0,left_weights=(8,8,4,1,1),right_weights=(0,0,0,0,1))
    with pytest.raises(ValueError):rechart_decoders(case,dict(mode='shear',control=0,targets=(1,)))
    with pytest.raises(ValueError):rechart_decoders(case,dict(mode='paired-flip',control=0,targets=(1,2)))
    with pytest.raises(ValueError):rechart_decoders(case,dict(mode='swap',control=0,targets=(1,4)))
    with pytest.raises(ValueError):transform_word(0,dict(mode='swap',control=1,targets=(1,2)),5)

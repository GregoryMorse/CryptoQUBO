import copy,json
from pathlib import Path
import numpy as np
import pytest
from compiler.order_two_decoder_quotient import recode_pure_cyclic_block
from scripts.probe_composed_order_two_quotients import inventory
from tests.test_cyclic_radix_lineage import parents


@pytest.mark.parametrize('swap',[False,True])
@pytest.mark.parametrize('mode',['canonical','nearest_parent_projection'])
def test_input_controlled_state_translation_preserves_both_full_cube_ports(swap,mode):
    _,parent=parents()
    if swap:
        for suffix in ('weights','offset'):
            parent['left_'+suffix],parent['right_'+suffix]=parent['right_'+suffix],parent['left_'+suffix]
    states=[3,4,5];shear=[1,2,3]
    chart,proof=recode_pure_cyclic_block(parent,states,mode='radix',local_radix=[1,2],base=2,
        encoder_mode=mode,drop_state_position=1 if mode!='canonical'else None,prefix_local_shear=shear)
    assert proof['arithmetic_identity_verified_on_entire_old_boolean_cube']
    assert proof['prefix_shear_is_decoder_recode_NOT_quadratic_energy_invariance']
    assert proof['kept_columns']==[0,1,2] and proof['prefix_local_shear_in_kept_column_order']==shear
    side='right'if swap else'left';other='left'if swap else'right'
    assert chart[side+'_weights'][:3]==[(parent[side+'_weights'][i]+4*d)%16 for i,d in enumerate(shear)]
    assert chart[other+'_weights'][:3]==parent[other+'_weights'][:3]
    words=np.asarray(chart['mapped_source_zero_words']);bits=(words[:,None]>>np.arange(chart['variables']))&1
    a=(chart['left_offset']+bits@chart['left_weights'])%16
    b=(chart['right_offset']+bits@chart['right_weights'])%16
    assert np.all(a*b%16==1) and len(set(map(int,a)))==8


def test_shear_metadata_is_part_of_the_exact_inventory_not_a_hidden_coordinate_change():
    _,parent=parents();source=dict(source_parent=parent)
    args=dict(pure_cyclic=True,whole_port_radices=True,use_verified_source_parent=True,
        target_local_digits=2,explicit_local_radices=[[1,2]],affine_bases=[0])
    original=inventory(source,**args)
    shifted=inventory(source,**args,prefix_local_shear=[1,0,0])
    assert original!=shifted
    assert shifted[0]['proof']['prefix_local_shear_in_kept_column_order']==[1,0,0]
    with pytest.raises(ValueError,match='prefix shear'):
        inventory(source,**args,prefix_local_shear=[1])
    with pytest.raises(ValueError,match='prefix shear'):
        inventory(source,**args,prefix_local_shear=[4,0,0])

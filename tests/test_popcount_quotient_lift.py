import copy
import numpy as np
import pytest
from compiler.popcount_affine_cell_catalog import build,carry,BITS,HIGH
from compiler.popcount_quotient_lift import nonlinear_masks,technology,instantiate,recognize,higher_specifications
from compiler.popcount_quotient_lift import verify
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf


@pytest.fixture(scope='module')
def library():return build()


def test_GF2_technology_masks_reconstruct_every_carry_modulo_affine_inputs(library):
    recipes,checked=technology(library)
    assert checked['raw_cells_covered']==896 and len(recipes)>76
    for e in library['entries']:
        masks=nonlinear_masks(e);F=carry(e)%2
        for j,mask in enumerate(masks):
            values=np.zeros(16,dtype=np.int64)
            for k,word in enumerate(HIGH):
                if mask>>k&1:values^=np.prod(BITS[:,[i for i in range(4)if word>>i&1]],axis=1)
            difference=F[:,j]^values
            affine=np.full(16,difference[0],dtype=np.int64)
            for i in range(4):affine^=BITS[:,i]*(difference[1<<i]^difference[0])
            assert np.array_equal(difference,affine)


def test_positive_lift_is_portable_complete_and_mutation_sensitive(library):
    parent=compile_shared_inverse_leaf(64)
    result=recognize(parent,library,seconds=20)
    assert result['candidate']is not None
    child=result['candidate']
    assert child['variables']==parent['variables']+3 and child['auxiliary_bits']==0
    assert verify(child)['unit_pairs']==64
    from compiler.affine_port_lift_certificate import verify as dispatch
    assert dispatch(child)['unit_pairs']==64
    assert verify_shared_leaf(child)['unit_pairs']==64
    changed=copy.deepcopy(child);changed['left_weights'][0]^=64
    with pytest.raises(ValueError):verify(changed)
    changed=copy.deepcopy(child);changed['affine_port_lift']['phase'][0]^=1
    with pytest.raises(ValueError):dispatch(changed)
    changed=copy.deepcopy(child);changed['affine_port_lift']['post_transforms']=[]
    with pytest.raises(ValueError):dispatch(changed)


def test_instantiation_cannot_hide_an_unneeded_counter_output(library):
    parent=compile_shared_inverse_leaf(64);entry=library['entries'][0]
    child=instantiate(parent,[0,1,2,3],entry,(1,0),[0]*6)
    assert child['variables']==8 and child['auxiliary_bits']==0
    assert child['right_weights'][-3:]==[0,64,64]
    assert child['affine_port_lift']['modes']==[1,0]


def test_higher_fanin_families_are_complete_literal_counts_and_have_degree_at_most_four(library):
    for size,raw,unique in((5,896,320),(6,512,327),(7,128,129)):
        recipes,checked=technology(library,size)
        assert checked['raw_cells_covered']==raw and len(recipes)==unique
        high=[word for word in range(1<<size)if word.bit_count()>=2]
        too_high=sum(1<<k for k,word in enumerate(high)if word.bit_count()>4)
        for spec in higher_specifications(size):
            assert spec['offset']>=0 and sum(spec['input_weights'])+spec['offset']<=7
            assert all(mask&too_high==0 for mask in nonlinear_masks(spec,size))

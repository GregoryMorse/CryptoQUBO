import copy,math
import pytest
from compiler.affine_decoder_equivalence import decoder_geometry_key,canonical_decoder_geometry
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


@pytest.mark.parametrize('modulus',[9,13,17,19,37,128])
def test_ANY_geometry_key_is_invariant_under_exact_port_and_cube_symmetries(modulus):
    parent=compile_shared_inverse_leaf(modulus);key=decoder_geometry_key(parent);n=parent['variables']
    for u in [v for v in range(1,modulus)if math.gcd(v,modulus)==1][:4]:
        p=copy.deepcopy(parent);order=list(reversed(range(n)))
        for side,multiplier in (('left',u),('right',pow(u,-1,modulus))):
            weights=p[side+'_weights'];offset=p[side+'_offset']
            mask=sum(1<<i for i in range(n)if i%2)
            p[side+'_offset']=(offset+sum(v for i,v in enumerate(weights)if mask>>i&1))*multiplier%modulus
            p[side+'_weights']=[(1-2*(mask>>i&1))*weights[i]*multiplier%modulus for i in order]
        for kind in ('offset','weights'):p['left_'+kind],p['right_'+kind]=p['right_'+kind],p['left_'+kind]
        # Source representative words may change: they are NOT part of ANY geometry.
        p['mapped_source_zero_words']=[0]
        assert decoder_geometry_key(p)==key


def test_ANY_key_never_identifies_a_different_target_or_physical_width():
    p=compile_shared_inverse_leaf(13);q=copy.deepcopy(p);q['target']=2
    assert decoder_geometry_key(p)!=decoder_geometry_key(q)
    q=copy.deepcopy(p);q['variables']+=1;q['left_weights']=[*q['left_weights'],0];q['right_weights']=[*q['right_weights'],0]
    assert decoder_geometry_key(p)!=decoder_geometry_key(q)


def test_empty_base_case_has_a_canonical_geometry():
    p=compile_shared_inverse_leaf(2)
    assert canonical_decoder_geometry(p)==(2,0,1,(1,1,()))


def test_order_two_column_NOTs_move_offsets_even_when_weight_signs_tie():
    p=dict(modulus=8,target=1,variables=3,left_offset=0,right_offset=1,
        left_weights=[4,0,4],right_weights=[0,4,4])
    key=decoder_geometry_key(p)
    for phase in range(8):
        q=copy.deepcopy(p)
        for side in ('left','right'):
            q[side+'_offset']=(p[side+'_offset']+sum(v for i,v in enumerate(p[side+'_weights'])if phase>>i&1))%8
        assert decoder_geometry_key(q)==key

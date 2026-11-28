"""Check the orbit-complement constructor against exhaustive small controls."""

from compiler.prime_inverse_reflection import compile_reflection_section, maximal_masks, reflection_geometry
from sat_qubo.shared_inverse_leaf import verify_shared_leaf


def test_maximal_masks_dominate_every_feasible_pin_pattern():
    groups=[(0,3),(4,7),(8,10),(12,13)]
    words=[w for g in groups for w in g]
    got=maximal_masks(words,groups,4)
    for mask in range(16):
        for b in range(16):
            if b&mask!=b:continue
            feasible=all(any(w&mask==b for w in g) for g in groups)
            assert feasible == any((mask&more,mask&bits)==(mask,b) for more,bits in got)


def test_selector_can_replace_a_full_inverse_section_without_extra_bits():
    parent=dict(modulus=3,target=1,variables=2,auxiliary_bits=0,left_offset=1,right_offset=1,
                left_weights=[1,1],right_weights=[1,0],coefficients=[0,1,0,0])
    zeros=verify_shared_leaf(parent)['all_zero_words']
    group,changes=reflection_geometry(parent,zeros,2)
    assert len(group)==1 and changes==3
    leaf=compile_reflection_section(parent,zeros,2,3,0)
    result=verify_shared_leaf(leaf)
    assert result['unit_pairs']==2 and leaf['variables']==1
    assert leaf['coefficients']==[0,0]

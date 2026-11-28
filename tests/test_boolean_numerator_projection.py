import pytest
from compiler.rational_boolean_coordinates import project,project_numerator


def source(m):
    return dict(modulus=m,target=1,variables=4,auxiliary_bits=0,
        left_offset=0,right_offset=0,left_weights=[1]*4,right_weights=[1]*4,coefficients=[0]*11)


WORDS=[w for w in range(16)if w.bit_count()%2==0]
FORM=dict(numerator=[0,1,1,1,-1],denominator=2)


def key(p):
    return tuple(p[k]if not isinstance(p[k],list)else tuple(p[k])for k in
        ('left_offset','right_offset','left_weights','right_weights','mapped_source_zero_words'))


def test_nonunit_denominator_projection_preserves_every_decoded_source_pair():
    parent=source(8)
    with pytest.raises(ValueError):project(parent,WORDS,FORM)
    proposals=project_numerator(parent,WORDS,FORM)
    assert proposals and min(p['proposed_variables']for p in proposals)==2
    for p in proposals:
        assert p['denominator_inversion_used']is False and p['denominator_is_unit']is False
        pairs=set()
        for w in p['mapped_source_zero_words']:
            pairs.add(tuple((p[s+'_offset']+sum(a*(w>>i&1)for i,a in enumerate(p[s+'_weights'])))%8
                            for s in('left','right')))
        assert pairs=={(w.bit_count(),w.bit_count())for w in WORDS}


def test_unit_denominator_agrees_with_older_modular_division_formula():
    assert {key(p)for p in project(source(7),WORDS,FORM)}=={key(p)for p in project_numerator(source(7),WORDS,FORM)}


def test_nonboolean_numerator_is_not_accepted_as_an_implicit_carry():
    with pytest.raises(ValueError):project_numerator(source(8),list(range(16)),FORM)


def test_unit_pivot_may_be_the_second_removed_coordinate():
    parent=source(8)
    parent.update(left_weights=[2,1,1,3],right_weights=[4,2,2,5])
    words=[0,1,6,8,9,14]
    proposals=project_numerator(parent,words,dict(numerator=[0,2,1,1,0],denominator=2))
    assert any(p['removed_pair']==[0,1]for p in proposals)

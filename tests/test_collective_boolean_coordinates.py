import pytest
from compiler.collective_boolean_coordinates import project_pair
from compiler.rational_boolean_coordinates import project_numerator


def fixture():
    # Half the even three-bit population and a separate one-hot sum are
    # Boolean. The first denominator is a nonunit modulo8.
    parent=dict(modulus=8,target=1,variables=5,auxiliary_bits=0,left_offset=0,
        right_offset=0,left_weights=[1,1,1,0,0],right_weights=[0,0,0,1,1],coefficients=[0]*16)
    words=[a|b for a in(0,3,5,6)for b in(0,8,16)]
    first=dict(numerator=[0,1,1,1,0,0],denominator=2)
    second=dict(numerator=[0,0,0,0,1,1],denominator=1)
    return parent,words,first,second


def test_two_noninverted_readouts_collectively_preserve_all_decoded_pairs():
    parent,words,a,b=fixture();proposals=project_pair(parent,words,a,b)
    assert proposals and min(p['proposed_variables']for p in proposals)==2
    expected={(w.bit_count() if w<8 else (w&7).bit_count(),int(bool(w&24)))for w in words}
    for p in proposals:
        pairs=set()
        for w in p['mapped_source_zero_words']:
            pairs.add(tuple((p[s+'_offset']+sum(v*(w>>i&1)for i,v in enumerate(p[s+'_weights'])))%8
                            for s in('left','right')))
        assert pairs==expected
        assert p['denominator_inversion_used']is False
    # A genuinely collective example: none of the three decoder columns is
    # collinear with another. Neither single readout can merge a pair, but
    # both readouts together replace all three coordinates by two.
    joint=dict(modulus=8,target=1,variables=3,auxiliary_bits=0,left_offset=0,right_offset=0,
        left_weights=[1,0,1],right_weights=[0,1,1],coefficients=[0]*7)
    care=[0,1,2,3,4]
    a=dict(numerator=[0,1,0,1],denominator=1)
    b=dict(numerator=[0,0,1,1],denominator=1)
    assert project_numerator(joint,care,a)==project_numerator(joint,care,b)==[]
    assert any(p['proposed_variables']==2 for p in project_pair(joint,care,a,b))


def test_nonboolean_collective_output_is_not_treated_as_a_free_wire():
    parent,words,a,b=fixture()
    with pytest.raises(ValueError):project_pair(parent,list(range(32)),a,b)

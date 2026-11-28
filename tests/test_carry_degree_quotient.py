import pytest
from compiler.carry_degree_quotient import profile,verify_obstruction


def cube(n):return tuple(sum(((word>>i)&1)<<word for word in range(1<<n))for i in range(n))


def test_degree_four_annihilator_excludes_a_degree_five_target_and_replays_every_column():
    cols=cube(5);target=1<<31;result=profile(cols,target,32)
    assert result['status']=='exact_carry_outside_parent_degree_space'
    dual=int(result['dual_row_mask_hex'],16)
    assert verify_obstruction(cols,target,32,4,dual)['independently_checked_original_monomials']==31
    with pytest.raises(ValueError):verify_obstruction(cols,target^1,32,4,dual)


def test_profile_identifies_minimum_degree_not_a_circuit_size_lower_bound():
    cols=cube(5)
    for degree in(2,3,4):
        target=cols[0]
        for j in range(1,degree):target&=cols[j]
        result=profile(cols,target,32)
        assert result['status']=='carry_in_parent_degree_space'and result['minimum_degree']==degree


def test_integer_affine_count_bits_have_the_claimed_degree_even_with_negative_weights():
    cols=cube(5)
    for weights,offset in(((1,1,1,1,1),0),((-3,2,1,-1,4),-2),((7,-8,3,4,-9),11)):
        for bit in(1,2):
            target=0
            for word in range(32):
                value=offset+sum(w*(word>>j&1)for j,w in enumerate(weights))
                target|=((value>>bit)&1)<<word
            result=profile(cols,target,32,maximum_degree=2**bit)
            assert result['status']in('carry_in_affine_parent_span','carry_in_parent_degree_space')

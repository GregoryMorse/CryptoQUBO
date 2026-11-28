import pytest
from compiler.joint_decoder_group_coordinates import subgroup,bases,local_radices,project,complement_centering_bases


def source():
    return dict(modulus=16,target=1,variables=6,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[4,4,4,0,0,0],right_weights=[0,0,0,4,4,4],
        mapped_source_zero_words=list(range(64)),arithmetic_only_NOT_a_QUBO=True)


def test_two_port_group_recoding_preserves_the_entire_source_cube_arithmetic():
    chart=source();columns=list(zip(chart['left_weights'],chart['right_weights']))
    H,found=bases(columns,16);assert len(H)==16
    for generators in found:
        p=project(chart,list(range(6)),generators,[[1,2],[1,2]],base=(4,8))
        assert p['proposed_variables']==4 and p['group_factor_orders']==[4,4]
        assert p['separator_constructed']is False


def test_expanded_dyadic_radix_is_allowed_but_not_claimed_to_be_a_QUBO():
    chart=source();H,found=bases(list(zip(chart['left_weights'],chart['right_weights'])),16)
    p=project(chart,list(range(6)),found[0],[[1,1,1],[1,2]])
    assert p['proposed_variables']==5 and len(p['mapped_source_zero_words'])==16
    assert local_radices(8)==[[1,2,4],[1,2,2,2]]


def test_nonbasis_or_incomplete_digits_and_fake_energy_fail_closed():
    chart=source()
    with pytest.raises(ValueError):project(chart,list(range(6)),[(4,0),(4,0)],[[1,2],[1,2]])
    with pytest.raises(ValueError):project(chart,list(range(6)),[(4,0),(0,4)],[[2],[1,2]])
    chart['coefficients']=[0]*22
    with pytest.raises(ValueError):project(chart,list(range(6)),[(4,0),(0,4)],[[1,2],[1,2]])


def test_bounded_group_profile_does_not_expand_unbounded_subgroups():
    with pytest.raises(ValueError):subgroup([(1,0)],65536)


def test_centering_enumerates_all_dyadic_roots_without_illegal_division():
    chart=source();chart['left_offset']=chart['right_offset']=2
    axes=list(range(6));new=[(4,0),(8,0),(0,4),(0,8)]
    found=complement_centering_bases(chart,axes,new)
    assert found==[[0,0],[0,8],[8,0],[8,8]]
    for b in found:
        proposal=project(chart,axes,[(4,0),(0,4)],[[1,2],[1,2]],base=b)
        for side in('left','right'):
            assert (2*proposal[side+'_offset']+sum(proposal[side+'_weights']))%16==0


def test_centering_checks_original_offsets_not_just_replaced_weight_sums():
    chart=source();new=[(4,0),(8,0),(0,4),(0,8)]
    assert complement_centering_bases(chart,list(range(6)),new)==[]
    chart['left_offset']=chart['right_offset']=6
    assert complement_centering_bases(chart,list(range(6)),new)==[[4,4],[4,12],[12,4],[12,12]]


def test_centering_does_not_admit_new_columns_outside_the_source_group():
    with pytest.raises(ValueError):complement_centering_bases(source(),list(range(6)),[(1,0)])


def test_retained_old_state_remains_a_real_decoder_coordinate():
    chart=source()
    p=project(chart,[1,2,3,4,5],[(4,0),(0,4)],[[1,2],[1,2]])
    assert p['proposed_variables']==5
    assert p['left_weights'][0]==4 and p['right_weights'][0]==0
    assert len(p['mapped_source_zero_words'])==24 and p['separator_constructed']is False

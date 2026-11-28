from scripts.mine_native_kernel_cells import active_axes,compact,mine


def test_native_support_projection_and_AND_full_cube_cover():
    q=[0,0,3,1,-2,-2,0]
    assert active_axes(q,3)==(0,1,2)
    assert compact(q,3,(0,1,2))==tuple(q)
    result=mine([q],3,[0,1,2,7],[4,5,6,3],seconds=2,maximum_support=3)
    assert result['maxQ']==3 and result['covered_wrong_rows']==[0,1,2,3]
    assert result['cells'][0]['primitive_minimum']==0


def test_parity_zero_relations_are_not_nonnegative_cells():
    B=[[1,0,0,-1,-1,0,0],[0,1,0,-1,0,-1,0],[0,0,1,0,-1,-1,0]]
    result=mine(B,3,[0,3,5,6],[4,7,1,2],seconds=2,maximum_support=3)
    assert not result['cells'] and result['remaining_wrong_rows']==[0,1,2,3]

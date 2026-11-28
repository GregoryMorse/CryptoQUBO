import pytest
from compiler.carry_cell_phase_search import linear_basis,reduce_phase,search,replay


def test_two_cascaded_cells_capture_a_function_parallel_quadratic_cells_miss():
    words=[w|8 for w in range(8)];cols=[sum((w>>i&1)<<j for j,w in enumerate(words))for i in range(4)]
    carry=cols[0]&cols[1]&cols[2]
    answer=search(cols,carry,8,seconds=5)
    assert answer['matches']and answer['complete']
    assert all(replay(m,cols,carry,8)for m in answer['matches'])


def test_affine_parent_carry_does_not_need_new_cells():
    cols=[0b1010,0b1100,0b1111];target=cols[0]^cols[2]
    answer=search(cols,target,4)
    assert answer['status']=='carry_already_linear_on_source_chart'
    assert reduce_phase(target,linear_basis(cols))[0]==0


def test_missing_constant_cannot_be_silently_used_as_a_free_phase():
    with pytest.raises(ValueError):search([0b1010,0b1100],0b1000,4)


def test_parallel_cell_case_is_not_missed_by_cascade_recognition():
    words=[w|16 for w in range(16)];cols=[sum((w>>i&1)<<j for j,w in enumerate(words))for i in range(5)]
    carry=(cols[0]&cols[1])^(cols[2]&cols[3])
    answer=search(cols,carry,16)
    assert answer['parallel_circuits']>0
    assert any(m['architecture']=='parallel'for m in answer['matches'])
    assert all(replay(m,cols,carry,16)for m in answer['matches'])

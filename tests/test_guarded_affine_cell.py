from compiler.guarded_affine_cell import sparse_affine_cell
from compiler.ternary_shifted_series import _program
from sat_qubo.shared_inverse_leaf import metrics


def test_nonboolean_affine_input_is_padded_on_its_local_parent_guard():
    # The child 1-y is nonnegative on Boolean y, but y=x0+x1 is
    # outside that range at 11. The inherited guard x0*x1 repairs it.
    child=[((-1,1),((0,{0:1,1:1}),))]
    guard=[((0,0,1,0),((0,0,1),(1,0,1)))]
    q,aliases,stats=sparse_affine_cell(child,guard)
    assert q==(-1,-1,1,1) and len(aliases)==2
    assert stats['chosen_multipliers']==(1,)
    assert stats['pre_guard_negative_words']==1


def test_composed_ternary_leaf_removes_both_coordinates_of_each_lift():
    trace=[]; guards=[]
    leaf,*_=_program(12,6,trace,guards)
    assert leaf['variables']==110 and leaf['auxiliary_bits']==0
    assert metrics(leaf)['maxh']==0
    assert [z[0] for z in trace]==['affine_product','affine_product']
    assert sum(a['local_rows'] for a in guards)==131072+8192
    improved,*_=_program(12,7)
    assert improved['variables']==110 and improved['auxiliary_bits']==0
    assert (metrics(improved)['maxQ'],metrics(improved)['maxJ'])==(41,8.25)
    guards=[]
    specialized,*_=_program(12,8,guard_trace=guards)
    assert specialized['variables']==109 and specialized['auxiliary_bits']==0
    assert (metrics(specialized)['maxQ'],metrics(specialized)['maxJ'])==(40,7.75)
    assert [g['carry_reuses_sign'] for g in guards]==[False,True]

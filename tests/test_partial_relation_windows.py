"""Small, solver-free regression controls for relation-window coordinates."""
from itertools import product
import numpy as np
from scripts.probe_partial_relation_windows import build_features
from scripts.audit_partial_relation_windows import monomials
from scripts.audit_conditional_scalar_charts import audit_trade
import pytest


def test_same_good_feature_different_wrong_output_must_not_be_merged():
    bits=np.asarray(tuple(product((0,1),repeat=2)),dtype=np.int64)
    A=np.column_stack([np.ones(len(bits),dtype=np.int64),bits])
    # On the care graph h=x, but x and h differ at every wrong-output point.
    old=np.column_stack([bits[:,0],np.zeros(len(bits),dtype=np.int64)])
    teacher={'cells':[{'forms':[(0,(1,0))]},{'forms':[(0,(0,1))]}]}
    case={'retained_input_axes':[],'pair':[0,1],'phase_mask':0,'roots':[]}
    native,wrong,bank=build_features(A,old,teacher,case,{'root_coefficients':[]})
    original=next(v for v in bank if v['name']=='teacher0.root0')
    output=next(v for v in bank if v['name']=='new_output')
    assert np.array_equal(original['good'],output['good'])
    assert not np.array_equal(original['bad'],output['bad'])
    assert np.array_equal(native[:,-1],1-wrong[:,-1])


def test_complement_duplicates_merge_only_when_both_functions_match():
    bits=np.asarray(tuple(product((0,1),repeat=2)),dtype=np.int64)
    A=np.column_stack([np.ones(len(bits),dtype=np.int64),bits])
    old=np.column_stack([bits[:,0],np.zeros(len(bits),dtype=np.int64)])
    teacher={'cells':[{'forms':[(0,(1,0)),(1,(-1,0))]},
                      {'forms':[(0,(0,1)),(1,(0,-1))]}]}
    case={'retained_input_axes':[],'pair':[0,1],'phase_mask':0,'roots':[]}
    _,_,bank=build_features(A,old,teacher,case,{'root_coefficients':[]})
    assert len(bank)==3
    assert all(v['good'][0]==0 for v in bank)
    assert len({(tuple(v['good']),tuple(v['bad']))for v in bank})==3


def test_partial_parity_obstruction_is_an_exact_signed_moment_identity():
    cube=monomials(3);rhs=np.zeros(8,dtype=np.int64);rhs[4]=1
    proof={'weights':[[1,-1],[2,-1],[4,-1],[7,-1],[8,1]],'exact_right_hand_sum':-1}
    assert audit_trade(cube,rhs,np.asarray([0,3,5,6]),proof)
    with pytest.raises(ValueError):audit_trade(cube,rhs,np.asarray([0,3,5,7]),proof)

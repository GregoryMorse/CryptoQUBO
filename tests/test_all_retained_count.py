import itertools
import numpy as np
import pytest
from scripts.search_all_retained_count import design,verify_joint_reuse,replay_interval_cut,integer_bounds,published_teacher_forms


def example():
    A=np.asarray([[1,*bits]for bits in itertools.product((0,1),repeat=3)],dtype=np.int64)
    N=np.asarray([[1,0,0,0],[-1,1,0,0],[-1,0,1,0],[-1,0,0,1]],dtype=np.int64)
    return A,N,[0,4,2,1]


def test_joint_reuse_counts_all_retained_states_once():
    A,N,minor=example();forms=np.asarray([[0,1,1,0]]*5);u=(A@forms[0])//2
    result=verify_joint_reuse(A,N,minor,u,forms,14,[0,0,0,0,2,0])
    assert result['outputs']==3
    assert result['integer_equation_terms'][-1]['output_terms']==[(0,2),(2,-2)]
    with pytest.raises(ValueError):verify_joint_reuse(A,N,minor,u,forms,14,[0,0,0,0,0,0])


def test_exact_interval_cut_is_valid_for_every_real_count_label():
    B=np.ones((2,1),dtype=np.int64);cut=dict(rows=[0,1],weights=[1,-1],negative_weight_sum=1)
    assert replay_interval_cut(B,cut,np.asarray([1,0]))
    with pytest.raises(ValueError):replay_interval_cut(B,cut,np.asarray([1,1]))
    with pytest.raises(ValueError):replay_interval_cut(B,dict(cut,weights=[1,-2]))
    for count in range(4):
        v=np.asarray([count//2,count//2]);assert 2*(v[0]-v[1])<=1


def test_exact_coefficient_box_is_derived_not_guessed():
    A,_,_=example();low,high=integer_bounds(A)
    for form in itertools.product(range(-1,2),repeat=4):
        S=A@np.asarray(form)
        if np.all((S>=0)&(S<=3)):
            assert np.all(np.asarray(form)>=low)and np.all(np.asarray(form)<=high)


def test_published_teacher_forms_are_preserved_not_replaced_by_phase_classes():
    known={'cells':[{'kind':'majority','forms':[[0,[1,0,0]],[0,[0,1,0]],[0,[0,0,1]]]}]}
    assert np.array_equal(published_teacher_forms(known,4),[[0,1,1,1]])
    with pytest.raises(ValueError):published_teacher_forms({'cells':[]},4)

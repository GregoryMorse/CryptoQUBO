import copy,time
import gurobipy as gp
import pytest
from compiler.fiber_threshold_classes import compile_fiber_classes,classifier_rectangle_conflicts,verify_classifier_conflict
from scripts.native_threshold_oracle import ThresholdOracle


def square_class():
    # Two local states0/1, external context bits1/2; one fiber per context.
    groups=[[2*i,2*i+1]for i in range(4)];data=compile_fiber_classes(groups,3)
    selectors={w:w+1 for g in groups for w in g}
    return data,selectors


def test_classifier_rectangles_forbid_XOR_labels_not_every_four_zero_words():
    data,selectors=square_class();cuts=classifier_rectangle_conflicts(data['classes'],selectors)
    assert len(cuts)==2 and data['local_axes']==[0]and data['context_axes']==[1,2]
    for p in cuts:assert verify_classifier_conflict(data['classes'],p,selectors)
    selected=[0,3,5,6]  # XOR of the two context bits chooses the local bit.
    assert any(set(p['zero_words'])==set(selected)for p in cuts)
    changed=copy.deepcopy(cuts[0]);changed['positive_integer_weights'][0]+=1
    with pytest.raises(ValueError,match='exactly zero'):verify_classifier_conflict(data['classes'],changed,selectors)


def test_classifier_oracle_accepts_AND_and_exactly_refutes_XOR():
    data,selectors=square_class()
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        oracle=ThresholdOracle(env,data['classes'],selectors)
        good=oracle.check(0,[0,2,4,7],time.monotonic()+3)
        bad=oracle.check(0,[0,3,5,6],time.monotonic()+3);oracle.close()
    assert good['exact_separator']is not None and good['conflict']is None
    assert bad['conflict']is not None
    assert len(bad['conflict']['group_indices'])<=4
    assert verify_classifier_conflict(data['classes'],bad['conflict'],selectors)


def test_unrelated_or_multiway_fiber_grammar_is_not_silently_pruned():
    with pytest.raises(ValueError,match='two-way'):compile_fiber_classes([[0,1,2]],3)
    with pytest.raises(ValueError,match='six'):compile_fiber_classes([[0,127]],7)
    data=compile_fiber_classes([[0],[1]],1);assert data['classes']==[]

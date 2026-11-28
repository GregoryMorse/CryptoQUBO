import copy
from pathlib import Path
import gurobipy as gp
import pytest
from scripts.probe_native_energy_ANY import search_chart,replay_chart,run,replay
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


@pytest.mark.parametrize('modulus',[13,17,23])
def test_native_energy_integer_recovery_accepts_complete_known_cells(modulus):
    leaf=compile_shared_inverse_leaf(modulus,coefficient_cap=2)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        result=search_chart(leaf,env,seconds=3,restarts=1,initial=leaf['coefficients'])
    assert replay_chart(result)['integer_positive_verified']
    assert result['candidate']['auxiliary_bits']==0
    changed=copy.deepcopy(result);p=changed['candidate'];m=p['modulus']
    p['left_weights']=[2*w%m for w in p['left_weights']];p['left_offset']=2*p['left_offset']%m
    p['right_weights']=[pow(2,-1,m)*w%m for w in p['right_weights']];p['right_offset']=pow(2,-1,m)*p['right_offset']%m
    with pytest.raises(ValueError,match='decoder'):replay_chart(changed)


def test_unseeded_native_energy_search_and_wrapper_replay(tmp_path,monkeypatch):
    import scripts.probe_native_energy_ANY as module
    monkeypatch.setattr(module,'ROOT',tmp_path)
    source=tmp_path/'source.json';atomic_json(source,dict(records=[dict(chart=compile_shared_inverse_leaf(13))]))
    result=run(source,tmp_path/'energy.json',maximum=1,seconds=3,restarts=2)
    assert replay(result)['integer_positives_replayed']==1
    changed=copy.deepcopy(result);changed['source']['sha256']='0'*64
    with pytest.raises(ValueError,match='source changed'):replay(changed)


def test_native_energy_search_accepts_the_exact_scaled_parity_cell():
    parent=dict(modulus=8,target=1,variables=3,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[2,4,4],right_weights=[2,4,4],coefficients=[0]*7,
        verification=dict(all_zero_words=list(range(8))))
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:result=search_chart(parent,env,seconds=2,anchor_units=2)
    assert replay_chart(result)['integer_positive_verified']
    assert len(result['integer_positive_anchor_words'])==2


def test_native_energy_search_rejects_incomplete_unit_coverage():
    parent=copy.deepcopy(compile_shared_inverse_leaf(13));parent['left_weights']=[0]*parent['variables']
    parent['left_offset']=1
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        with pytest.raises(ValueError,match='every unit'):search_chart(parent,env,seconds=2)


@pytest.mark.parametrize('modulus',[17,23])
def test_unseeded_native_energy_search_rediscovers_easy_complete_cells(modulus):
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        result=search_chart(compile_shared_inverse_leaf(modulus,coefficient_cap=2),env,seconds=4,restarts=2)
    assert replay_chart(result)['integer_positive_verified']


def test_partial_anchors_cover_distinct_ambiguous_units_only():
    import numpy as np
    from scripts.probe_native_energy_ANY import anchor_rows
    groups=[[0],[1,2],[3,4],[5,6],[7]];preferred=[0,2,4,6,7]
    for restart in range(4):
        rows=anchor_rows(groups,preferred,8,np.random.default_rng(7),restart)
        assert len(rows)==3 and all(len(set(rows)&set(g))==1 for g in groups if len(g)>1)
        assert not(set(rows)&{0,7})
    assert anchor_rows(groups,preferred,0,np.random.default_rng(7),0)==[]

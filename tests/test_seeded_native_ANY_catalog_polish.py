import copy
from pathlib import Path

import gurobipy as gp
import pytest

from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, inverse_leaf_fingerprint, verify_shared_leaf
from scripts.seeded_native_ANY_catalog_polish import current_seed, run, replay
from scripts.probe_small_chart_ANY_sections import solve_ANY
from scripts.polish_streaming_fixed_leaf import atomic_json


def test_seed_normalization_keeps_polynomial_but_not_inherited_literal_gauge():
    parent=compile_shared_inverse_leaf(13);parent=copy.deepcopy(parent)
    parent['cell_chart_is_before_complement']=True;parent['selected_complement_gauge_word']=7
    seed=current_seed(parent)
    assert inverse_leaf_fingerprint(seed)==inverse_leaf_fingerprint(parent)
    assert 'cell_chart_is_before_complement'not in seed
    assert seed['mapped_source_zero_words']==verify_shared_leaf(seed)['all_zero_words']
    assert seed['source_coordinate_proposal']['source_fingerprint']==inverse_leaf_fingerprint(parent)


def test_seeded_joint_ANY_always_retains_complete_verified_seed():
    seed=current_seed(compile_shared_inverse_leaf(13))
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        result=solve_ANY(seed,env,seconds=2,seed=seed)
    audit=verify_shared_leaf(result['candidate'])
    assert audit['unit_pairs']==12
    assert result['verified_seed_maxQ']==2
    assert result['candidate']['auxiliary_bits']==0


def test_seeded_ANY_wrapper_binds_snapshot_and_parent(tmp_path,monkeypatch):
    import scripts.seeded_native_ANY_catalog_polish as module
    monkeypatch.chdir(tmp_path);monkeypatch.setattr(module,'ROOT',tmp_path)
    path=tmp_path/'catalog.json';atomic_json(path,dict(entries=[compile_shared_inverse_leaf(7)]))
    monkeypatch.setattr(module,'SHARED_CATALOG',path)
    result=run(Path('polish.json'),[7],seconds=2)
    assert replay(result)['verified_seeded_ANY_results']==1
    bad=copy.deepcopy(result);bad['source']['sha256']='0'*64
    with pytest.raises(ValueError,match='snapshot changed'):replay(bad)
    bad=copy.deepcopy(result);bad['records'][0]['candidate']['left_offset']+=1
    with pytest.raises(ValueError):replay(bad)

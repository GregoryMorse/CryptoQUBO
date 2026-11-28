import copy
import json
from pathlib import Path
import gurobipy as gp
import numpy as np
import pytest
from compiler.quadratic_zero_implications import axis_cube_rules,rule_from_identity,replay_rule
from scripts.polish_streaming_fixed_leaf import features
from scripts.synthesize_joint_cyclic_inverse_cell import solve
from scripts.synthesize_cyclic_cell_geometry_benders import replay_geometry
from scripts.synthesize_cyclic_cell_geometry_benders import build_bank
from tests.test_cyclic_radix_lineage import parents


def test_zero_geometry_implications_are_exact_not_a_Sidon_proxy():
    _,F=features(range(8),3)
    rule=rule_from_identity(F,dict(zero_rows=[0,3,5,6],zero_weights=[-1]*4,gap_rows=[1,2,4,7],gap_weights=[1]*4))
    assert rule['forced_zero_words']==[1,2,4,7] and replay_rule(F,rule)
    bad=copy.deepcopy(rule);bad['forced_zero_words']=[1]
    with pytest.raises(ValueError,match='changed'):replay_rule(F,bad)
    assert len(axis_cube_rules(3,512))==2


def test_joint_geometry_master_preserves_verified_seeds_and_finds_small_compact_cells():
    _,parent=parents()
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        yes=solve(parent,3,env,seconds=4,seed_parent=True,method='geometry_benders')
        smaller=solve(parent,2,env,seconds=4,method='geometry_benders')
    for result in(yes,smaller):
        assert result['candidate']is not None and result['candidate']['verification']['unit_pairs']==8
        assert result['master_has_no_QUBO_coefficients']
        replay_geometry(result)
    assert smaller['candidate']['variables']==5


def test_geometry_bank_reuses_exact_rules_across_unrelated_arithmetic_contexts(tmp_path):
    rules=axis_cube_rules(3,10)
    seed=tmp_path/'seed.json';seed.write_text(json.dumps(dict(
        format='cryptoqubo.nonnegative-quadratic-zero-geometry-bank.v1',variables=3,rules=rules)))
    result=tmp_path/'run.json';result.write_text(json.dumps(dict(records=[dict(engine='geometry_sat',
        problem=dict(input_variables=1,target_state_digits=2),learned_zero_implications=rules)])))
    bank=build_bank([seed,result],tmp_path/'bank.json',variables=3,cube_limit=0)
    assert len(bank['rules'])==2 and bank['source_refs'][1]['new_rules']==0

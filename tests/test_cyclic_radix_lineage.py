import copy,json
from pathlib import Path
import gurobipy as gp
import pytest
from compiler.order_two_decoder_quotient import (
    lifted_cyclic_state_radices,single_deletion_cyclic_radices,cyclic_radix_covers,recode_pure_cyclic_block)
from sat_qubo.modular_cache import _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import verify_shared_leaf
from scripts.solve_active_native_chart import solve as fixed_feasibility
from scripts.probe_small_chart_ANY_sections import solve_ANY


def parents():
    old=dict(modulus=8,target=1,variables=4,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[2,4,0,4],right_weights=[6,0,4,0],coefficients=list(_zero_auxiliary_vector(
            0,[1]*4,{(0,1):2,(0,2):-2,(0,3):-2,(1,2):-2,(1,3):-2,(2,3):2})))
    new=dict(modulus=16,target=1,variables=6,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[10,0,8,4,4,4],right_weights=[2,4,8,0,0,0],
        coefficients=list(_zero_auxiliary_vector(0,[0,3,0,1,1,1],{(1,3):-2,(1,4):-2,(1,5):-2})))
    for point in(old,new):point['mapped_source_zero_words']=verify_shared_leaf(point)['all_zero_words']
    return old,new


def test_all_parent_lifts_and_covering_deletions_are_small_exact_families():
    lifts=lifted_cyclic_state_radices([1,6,4,4],8)
    assert set(lifts)=={(1,2,4,4,8),(1,4,4,6,8),(2,4,4,7,8),(4,4,6,7,8)}
    assert set(single_deletion_cyclic_radices([1,6,12,12,8,8],16))=={(1,4,4,6,8),(1,4,6,8,8)}
    assert all(cyclic_radix_covers(w,16)for w in lifts)
    with pytest.raises(ValueError,match='complete'):lifted_cyclic_state_radices([2,4],8)


def test_frontier_binds_both_actual_verified_parents(tmp_path,monkeypatch):
    import scripts.build_local_state_radix_frontier as frontier
    monkeypatch.chdir(tmp_path);monkeypatch.setattr(frontier,'ROOT',tmp_path)
    old,new=parents();Path('old.json').write_text(json.dumps(dict(source_parent=old)))
    Path('new.json').write_text(json.dumps(dict(source_parent=new)))
    report=frontier.run(Path('old.json'),Path('new.json'),Path('family.json'),3)
    assert frontier.replay(report)['arithmetic_radix_candidates']==2
    bad=copy.deepcopy(report);bad['frontier']['candidates'][0]['radix'][0]=0
    with pytest.raises(ValueError,match='frontier changed'):frontier.replay(bad)


def test_target_digit_count_is_independent_of_old_state_count(tmp_path,monkeypatch):
    import scripts.probe_composed_order_two_quotients as probe
    monkeypatch.chdir(tmp_path);monkeypatch.setattr(probe,'ROOT',tmp_path)
    _,parent=parents();Path('source.json').write_text(json.dumps(dict(source_parent=parent)))
    report=probe.run(Path('source.json'),Path('target.json'),seconds=10,pure_cyclic=True,
        whole_port_radices=True,use_verified_source_parent=True,target_local_digits=2,
        explicit_local_radices=[[1,2]])
    assert probe.replay(report)['integer_positives']>=1
    assert all(row['chart']['variables']==5 for row in report['records'])


def test_nonlocal_ANY_control_survives_a_failed_canonical_local_encoder(tmp_path,monkeypatch):
    parent,_=parents();chart,_=recode_pure_cyclic_block(parent,[1,3],mode='radix',local_radix=[1,1])
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        fixed=fixed_feasibility(chart,env,seconds=2)
        assert fixed['exact_farkas']is not None and fixed['candidate']is None
        result=solve_ANY(chart,env,seconds=4)
    assert result['candidate']is not None
    assert verify_shared_leaf(result['candidate'])['unit_pairs']==4
    assert result['candidate']['auxiliary_bits']==0
    import scripts.probe_composed_order_two_quotients as probe
    monkeypatch.chdir(tmp_path);monkeypatch.setattr(probe,'ROOT',tmp_path)
    Path('source.json').write_text(json.dumps(dict(source_parent=parent)))
    report=probe.run(Path('source.json'),Path('any.json'),seconds=10,maximum=2,pure_cyclic=True,
        whole_port_radices=True,use_verified_source_parent=True,target_local_digits=2,
        explicit_local_radices=[[1,1]],any_seconds=4)
    verified=probe.replay(report)
    assert verified['ANY_recovered_integer_positives']>=1
    assert verified['exact_fixed_teacher_negatives']>=1


def test_parent_projection_preserves_context_when_a_value_only_encoder_fails(tmp_path,monkeypatch):
    import scripts.probe_composed_order_two_quotients as probe
    monkeypatch.chdir(tmp_path);monkeypatch.setattr(probe,'ROOT',tmp_path)
    parent,_=parents();Path('source.json').write_text(json.dumps(dict(source_parent=parent)))
    report=probe.run(Path('source.json'),Path('nearest.json'),seconds=10,maximum=2,pure_cyclic=True,
        whole_port_radices=True,use_verified_source_parent=True,target_local_digits=2,
        explicit_local_radices=[[1,1]],encoder_mode='nearest_parent_projection',affine_bases=[0])
    assert probe.replay(report)['integer_positives']==1
    assert report['records'][0].get('ANY_feasibility')is None
    bad=copy.deepcopy(report);bad['inventory_parameters']['encoder_mode']='canonical'
    with pytest.raises(ValueError,match='quotient changed'):probe.replay(bad)


def test_nearest_projection_can_delete_one_state_digit_without_changing_labels():
    _,parent=parents()
    for dropped in range(3):
        chart,proof=recode_pure_cyclic_block(parent,[3,4,5],mode='radix',local_radix=[1,2],
            encoder_mode='nearest_parent_projection',drop_state_position=dropped)
        assert chart['variables']==5
        assert proof['arithmetic_identity_verified_on_entire_old_boolean_cube']

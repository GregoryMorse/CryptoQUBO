import copy
from pathlib import Path

import pytest

from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_small_chart_cube_sat_lp import run as native_search
import scripts.search_threshold_native_frontier as frontier


def test_active_Farkas_equality_positions_are_mapped_to_actual_cube_words(tmp_path,monkeypatch):
    import gurobipy as gp
    from scripts.solve_active_native_chart import solve
    monkeypatch.chdir(tmp_path);monkeypatch.setattr(frontier,'ROOT',tmp_path)
    # Exact three-bit parity obstruction, with nonconsecutive required words.
    chart=dict(modulus=7,target=1,variables=3,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[1,2,3],right_weights=[6,2,3],mapped_source_zero_words=[0,3,5,6])
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:f=solve(chart,env,seconds=2)
    assert f['exact_farkas']is not None
    atomic_json(Path('fixed.json'),dict(records=[dict(feasibility=f)]))
    warm,refs=frontier.load_warm(chart,[Path('fixed.json')])
    assert len(warm['exact_Farkas_conflicts'])==1
    assert set(warm['exact_Farkas_conflicts'][0]['zero_rows'])<=set(chart['mapped_source_zero_words'])
    assert refs[0]['unique_Farkas_clauses_loaded']==1


def test_classifier_conflicts_are_not_dropped_during_wrapper_warm_import(tmp_path,monkeypatch):
    monkeypatch.chdir(tmp_path);monkeypatch.setattr(frontier,'ROOT',tmp_path)
    # A tiny arithmetic control with a deliberately free witness bit.
    # This tests proof import, not a zero-auxiliary catalog proposal.
    chart=dict(modulus=8,target=1,variables=3,auxiliary_bits=1,left_offset=1,right_offset=1,
        left_weights=[2,4,0],right_weights=[2,4,0])
    result=native_search(chart,Path('core.json'),seconds=2,maximum_cuts=0,use_threshold_grammar=True)
    assert result['exact_classifier_conflicts']
    atomic_json(Path('old.json'),dict(records=[dict(native_result=result)]))
    warm,refs=frontier.load_warm(chart,[Path('old.json')])
    assert len(warm['exact_classifier_conflicts'])==len(result['exact_classifier_conflicts'])
    assert refs[0]['unique_classifier_clauses_loaded']==len(result['exact_classifier_conflicts'])


def test_explicit_portfolio_indices_can_resume_only_the_unresolved_question():
    from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
    source=dict(records=[dict(chart=compile_shared_inverse_leaf(m))for m in(13,17)])
    selected,inventory=frontier.select_portfolio(source,1,[1])
    assert [r['source_record_index']for r in selected]==[1]
    assert len(inventory)==2
    with pytest.raises(ValueError,match='unavailable'):frontier.select_portfolio(source,1,[2])


def test_threshold_frontier_reuses_source_bound_native_proofs_and_replays(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(frontier, 'ROOT', tmp_path)
    chart = dict(modulus=8, target=1, variables=3, auxiliary_bits=0,
                 left_offset=1, right_offset=1,
                 left_weights=[2, 4, 4], right_weights=[2, 4, 4],
                 verification=dict(all_zero_words=list(range(8))))
    atomic_json(Path('source.json'), dict(records=[dict(chart=chart)]))
    cold = native_search(chart, Path('cold.json'), seconds=2, maximum_cuts=0)
    atomic_json(Path('warm.json'), dict(records=[dict(ANY_result=cold)]))
    result = frontier.run(Path('source.json'), Path('out.json'), [Path('warm.json')],
                          seconds=2, maximum=1, maximum_models=10)
    assert frontier.replay(result)['integer_positives_replayed'] == 1
    assert result['records'][0]['native_result']['threshold_selector_grammar']
    changed = copy.deepcopy(result)
    changed['records'][0]['verified_warm_sources'][0]['sha256'] = '0' * 64
    with pytest.raises(ValueError, match='warm sources'):
        frontier.replay(changed)
    changed = copy.deepcopy(result)
    changed['source']['sha256'] = '0' * 64
    with pytest.raises(ValueError, match='source changed'):
        frontier.replay(changed)

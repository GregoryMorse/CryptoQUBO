from itertools import combinations
from pathlib import Path
import json
import numpy as np
import pytest

from scripts.search_counted_half_state_merges import (
    contracted_case, parity_case, recover_farkas, replay_farkas, restore_shared, quarter_window_cases,
    find_parity_cube_obstruction,
    contextual_quarter_cases,
)
from scripts.search_routed_copy_inverse_leaf import rows


@pytest.fixture(scope='module')
def base():
    return contracted_case()


@pytest.mark.parametrize('merged', [(16, 17), (16, 18), (17, 18), (16, 17, 18)])
def test_projection_preserves_decoder_truth_and_all_unit_prefixes(base, merged):
    child=parity_case(base, merged)
    assert child['width']==21-len(merged)
    assert 'seed' not in child  # A projection is not a known feasible QUBO.
    assert len(child['selected'])==len(base['selected'])==256
    assert not np.any(rows(child, child['selected'])[2])
    for word in np.random.default_rng(429).integers(0, 1 << 20, 128):
        word=int(word)
        new=(sum(((word >> i) & 1) << j for j, i in enumerate(child['kept_axes']))
             | ((sum(word >> i & 1 for i in merged) % 2) << len(child['kept_axes'])))
        for side in ('left', 'right'):
            before=(base[side+'_offset']+sum(w*(word >> i & 1) for i,w in enumerate(base[side+'_weights']))) % 4096
            after=(child[side+'_offset']+sum(w*(new >> i & 1) for i,w in enumerate(child[side+'_weights']))) % 4096
            assert before==after
    leaf=restore_shared(child, (0,)*(child['width']*(child['width']+1)//2+1))
    assert 'verification' not in leaf
    counted=2+sum(bool(a) for a in leaf['left_weights'])+sum(bool(b) for b in leaf['right_weights'])
    assert counted==37-len(merged)  # Both odd offsets and both sides of COPY ports counted.


def toy_parity():
    return dict(width=3, modulus=8, left_offset=1, right_offset=1,
                left_weights=(4,4,4), right_weights=(0,0,0), selected=(0,3,5,6))


def test_unbounded_farkas_certificate_is_replayed_without_feature_builder():
    case=toy_parity(); words=(1,2,4,7)
    _,F,b=rows(case, words); _,Z,_=rows(case, case['selected'])
    proof=recover_farkas(case, words, F,b,Z, -np.ones(4),np.ones(4))
    assert proof['positive_rhs']==4
    assert replay_farkas(case, proof)['all_quadratic_moments_zero']
    corrupt=dict(proof, positive_rhs=3)
    with pytest.raises(ValueError):
        replay_farkas(case, corrupt)


def test_direct_cube_recognition_requires_invalid_opposite_vertices():
    case=toy_parity()
    proof=find_parity_cube_obstruction(case)
    assert proof['positive_rhs']==4 and not proof['solver_used']
    assert proof['native_cube_disjoint_directions']
    # Same zero geometry, but every opposite vertex is ALSO valid: no obstruction.
    valid=dict(case, left_weights=(0,0,0))
    assert find_parity_cube_obstruction(valid) is None
    with pytest.raises(ValueError):
        find_parity_cube_obstruction(dict(case, width=21))
    corrupt=dict(proof, inequality_word_weights=[(1,-1)])
    with pytest.raises(ValueError):
        replay_farkas(case, corrupt)


@pytest.mark.parametrize('merged', [(1,16), (16,16), (16,), (16,17,18,19)])
def test_only_real_half_modulus_states_can_be_merged(base, merged):
    with pytest.raises(ValueError):
        parity_case(base, merged)


@pytest.mark.parametrize('digits', [(1,2), (1,1,2), (1,1,2,2)])
def test_uniform_quarter_code_is_a_counted_multi_output_window(base, digits):
    cases=list(quarter_window_cases(base, digits))
    assert cases
    signatures=set()
    for case in cases:
        assert case['width']==14+len(digits)
        assert len(case['selected'])==len(set(case['selected']))==256
        assert not np.any(rows(case, case['selected'])[2])
        assert case['quarter_code'] not in signatures
        signatures.add(case['quarter_code'])
        for residue,word in enumerate(case['quarter_code']):
            assert sum(w*(word >> i & 1) for i,w in enumerate(digits)) % 4 == residue
        leaf=restore_shared(case, (0,)*(case['width']*(case['width']+1)//2+1))
        counted=2+sum(bool(v) for v in leaf['left_weights'])+sum(bool(v) for v in leaf['right_weights'])
        assert counted==30+len(digits)


@pytest.mark.parametrize('control',[0,3,19])
def test_contextual_code_uses_only_a_retained_already_counted_port(base,control):
    cases=list(contextual_quarter_cases(base,control))
    assert len(cases)==128
    for case in cases:
        assert case['width']==17 and len(case['selected'])==256
        assert case['kept_axes'][case['quarter_context_child_axis']]==control
        assert control not in case['merged_axes']
        for residue in range(4):
            for bit in (0,1):
                word=case['quarter_code'][2*residue+bit]
                assert sum(v*(word >> i & 1) for i,v in enumerate((1,1,2))) % 4 == residue
    with pytest.raises(ValueError):
        list(contextual_quarter_cases(base,16))


def test_all_saved_uniform_obstructions_replay_against_frozen_source():
    root=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001'
    saved=json.loads((root/'round431/cube_census.json').read_text())
    frozen=contracted_case(source=saved['source'])
    cases=[parity_case(frozen,g) for size in (2,3) for g in combinations((16,17,18),size)]
    for digits in ((1,2),(1,1,2),(1,1,2,2)):
        cases.extend(quarter_window_cases(frozen,digits))
    assert len(cases)==len(saved['records'])==77
    for case,record in zip(cases,saved['records']):
        assert list(case['merged_axes'])==record['merged_axes']
        assert replay_farkas(case,record['exact_cube_proof'])['rhs']==4


def test_all_saved_context_obstructions_replay_against_frozen_source():
    root=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001'
    saved=json.loads((root/'round432/contextual_codes.json').read_text())
    frozen=contracted_case(source=saved['source'])
    records={(r['control_source_axis'],tuple(r['quarter_code'])):r for r in saved['records']}
    checked=0
    for control in saved['controls']:
        for case in contextual_quarter_cases(frozen,control):
            record=records.get((control,case['quarter_code']))
            if record is None:
                continue
            proof=record['cube_proof'] or record.get('coefficient_search',{}).get('exact_proof')
            if proof:
                assert replay_farkas(case,proof)['rhs']>0
                checked+=1
    assert checked==1684  # Four further numeric infeasibilities remain UNRESOLVED, not proofs.

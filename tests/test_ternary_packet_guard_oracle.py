from itertools import product
import json
from pathlib import Path

import pytest

from sat_qubo.modular_cache import _zero_auxiliary_vector
from scripts.optimize_ternary_packet_guards import GuardOracle, evaluate, native_guards
from scripts.compile_ternary_joint_window import assemble_transfer, select_packet


def _load(round_number,name):
    folder=Path(__file__).resolve().parents[1]/'research_results'/'compact_campaign_20261001'
    return json.loads((folder/f'round{round_number}'/name).read_bytes())


def test_two_channel_minimum_and_backtracking_against_full_cube():
    # Noncontiguous scopes, distinct violation classes, a negative packet
    # energy, and one completely unused bit exercise the factor operations.
    packet=_zero_auxiliary_vector(9,[2,0,-1,0,4,0],{(0,4):-10,(1,3):-7,(0,3):2})
    guards=[_zero_auxiliary_vector(0,[1,0,0,0,1,0],{(0,4):-2}),
            _zero_auxiliary_vector(0,[0,0,0,0,0,0],{(1,3):1}),
            _zero_auxiliary_vector(1,[0,0,-1,-1,0,0],{(2,3):1})]
    oracle=GuardOracle(packet,guards,6)
    for weights in ([0,0,0],[0,2,1],[1,6,8],[12,9,21]):
        mins=[[],[]]
        for x in product((0,1),repeat=6):
            g=[evaluate(q,x) for q in guards]
            mins[bool(any(g))].append(evaluate(packet,x)+sum(w*v for w,v in zip(weights,g)))
        assert [r['energy'] for r in oracle.minimum(weights)]==list(map(min,mins))


def test_guard_oracle_does_not_round_forged_coefficients():
    with pytest.raises(ValueError,match='literal integer'):
        GuardOracle([.5,0],[],1)


def test_guard_certificate_and_adjacent_uniform_boundary():
    cert=_load(2819,'nonuniform_guard_dp.json')
    q,*_=select_packet(_load(2818,'packet_raw_polish_weight8.json'),
                      _load(2817,'native_removed_sum_screen.json'))
    guards=native_guards()
    assert list(map(list,guards))==cert['guard_coefficients']
    oracle=GuardOracle(q['coefficients'],guards,42)
    assert oracle.width==14
    good,bad=oracle.minimum(cert['weights'])
    assert good['energy']==0 and bad['energy']==1
    assert oracle.minimum([17]*len(guards))[1]['energy']<1
    assert oracle.minimum([18]*len(guards))[1]['energy']==1


def test_compilation_replays_refit_and_both_affine_decoders():
    cert=_load(2819,'guarded_refit_cap32_near.json')
    source=_load(2817,'native_removed_sum_screen.json')
    out=assemble_transfer(cert,source,10,3,optimize_gauge=True,ordered_guards=True,
                          guard_certificate=cert)
    expected=_load(2819,'compiled_p3_r10_refit32.json')
    assert out['metrics']==expected['metrics'] and out['metrics']['maxQ']<=64
    assert out['leaf']['variables']==61 and out['leaf']['auxiliary_bits']==0
    assert out['guard_proof']['off_promise_minimum']['energy']==1
    assert out['independent_coverage']['covered_unit_pairs']==39366
    for side in ('left','right'):
        assert out['leaf'][side+'_offset']==expected['leaf'][side+'_offset']
        assert tuple(out['leaf'][side+'_weights'])==tuple(expected['leaf'][side+'_weights'])

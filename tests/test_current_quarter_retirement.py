from pathlib import Path
import json
import pytest
from scripts.probe_current_quarter_retirement import uniform_codes,quarter_case,quarter_geometry,contextual_codes,contextual_case
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.search_counted_half_state_merges import quarter_window_cases,normalized_quarter_grammar,find_parity_cube_obstruction


def test_generic_uniform_quarter_code_grammar_matches_previously_verified4096_grammar():
    root=Path(__file__).resolve().parents[1]
    source=json.loads((root/'research_results/compact_campaign_20261001/round557/current8192.json').read_text())['source']
    base=audited_active_core(source);axes,kept,weights,unit=quarter_geometry(base)
    assert axes==(11,13,15,16,17,18) and weights==(1,3,3,2,2,2) and unit==1024
    for digits,phase in normalized_quarter_grammar():
        old={c['quarter_code']:c for c in quarter_window_cases(base,digits,affine_phase=phase)}
        new={code:quarter_case(base,digits,phase,code) for code in uniform_codes(digits,phase)}
        assert set(old)==set(new)
        for code,c in new.items():
            for key in ('selected','left_weights','right_weights','left_offset','right_offset','width'):
                assert c[key]==old[code][key]


def test_native_cube_filter_accepts22bit_bounded_chart_but_rejects_larger_allocation():
    case=dict(width=22,modulus=2,left_offset=1,right_offset=1,
        left_weights=(0,)*22,right_weights=(0,)*22,selected=(0,))
    assert find_parity_cube_obstruction(case) is None
    case.update(width=23,left_weights=(0,)*23,right_weights=(0,)*23)
    with pytest.raises(ValueError,match='limits'):find_parity_cube_obstruction(case)


def test_generic_context_codes_match_old4096_context_and_parity_context_has_no_hidden_state():
    from scripts.search_counted_half_state_merges import contextual_quarter_cases
    from scripts.search_routed_copy_inverse_leaf import rows
    import numpy as np
    root=Path(__file__).resolve().parents[1]
    source=json.loads((root/'research_results/compact_campaign_20261001/round557/current8192.json').read_text())['source']
    base=audited_active_core(source);digits=(1,1,2)
    old={tuple(c['quarter_code']):c for c in contextual_quarter_cases(base,0)}
    new={c:contextual_case(base,digits,0,c,(0,)) for c in contextual_codes(digits,0)}
    assert set(old)==set(new) and len(new)==128
    for code,c in new.items():
        for key in ('selected','left_weights','right_weights','left_offset','right_offset','width'):
            assert c[key]==old[code][key]
        parity=contextual_case(base,digits,0,code,(0,19))
        assert parity['width']==c['width'] and not np.any(rows(parity,parity['selected'])[2])
    with pytest.raises(ValueError,match='retained'):
        contextual_case(base,digits,0,next(iter(new)),(11,))


def test_field_ray_lifts_to_exact_full_word_proof_without_a_solver():
    import numpy as np
    from scripts.probe_current_quarter_retirement import field_design,integer_field_obstruction
    from scripts.search_counted_half_state_merges import replay_farkas
    case=dict(width=3,modulus=8,left_offset=1,right_offset=1,left_weights=(4,4,4),
        right_weights=(0,0,0),selected=(0,3,5,6),new_quarter_digits=(2,2,2))
    G,h=field_design(case)
    assert not np.any(G.sum(axis=0)) and h.sum()==16
    proof=integer_field_obstruction(case,G,h,-np.ones(len(h)))
    assert proof is not None and proof['positive_rhs']==16
    assert replay_farkas(case,proof)['all_quadratic_moments_zero']
    proof['positive_rhs']+=1
    with pytest.raises(ValueError):replay_farkas(case,proof)


def test_anchor_really_retains_each_physical_state_and_all_arithmetic_prefixes():
    import numpy as np
    from scripts.search_routed_copy_inverse_leaf import rows
    root=Path(__file__).resolve().parents[1]
    source=json.loads((root/'research_results/compact_campaign_20261001/round577/independent42Q16.json').read_text())['shared_leaf']
    base=audited_active_core(source);all_axes=quarter_geometry(base)[0]
    assert all_axes==(16,17,18,21,22,23,24)
    for anchor in all_axes:
        anchored=dict(base,protected_quarter_axes=(anchor,))
        axes,kept,weights,unit=quarter_geometry(anchored)
        assert anchor in kept and anchor not in axes and len(axes)==6 and len(kept)==19
        for digits in ((1,1,1),(1,1,2),(1,2,2)):
            for phase in range(4):
                case=quarter_case(anchored,digits,phase,next(uniform_codes(digits,phase)))
                assert case['width']==22 and len(case['selected'])==512
                assert case['left_weights'][kept.index(anchor)]==base['left_weights'][anchor]
                assert not np.any(rows(case,case['selected'])[2])
                # Count the actual nonzero ports plus the two affine offsets
                # and three opposite, independently restored high digits.
                assert 8+sum(bool(w) for w in case['left_weights'])+sum(bool(w) for w in case['right_weights'])==39
    for anchors in ((0,),(16,16),(16,17,18,21)):
        with pytest.raises(ValueError):quarter_geometry(dict(base,protected_quarter_axes=anchors))

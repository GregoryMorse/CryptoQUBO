from scripts.search_adaptive_inverse_section import chart_menu,legacy,run_chart
from sat_qubo.shared_inverse_leaf import verify_shared_leaf


def test_adaptive_lp_recovers_exact_complement_section():
    source = dict(modulus=3,target=1,variables=2,auxiliary_bits=0,left_offset=1,right_offset=1,
                  left_weights=[1,0],right_weights=[0,1],coefficients=[1,1,-2,0])
    source['verification'] = verify_shared_leaf(source)
    result = run_chart(source,source,'tiny_control',3,5,0)
    assert result['status']=='verified_rational'
    assert result['rational_certificate']['normalized_maxQ']=='2'
    assert result['rational_certificate']['full_replay']['assignments']==4


def test_legacy_radix_transfer_preserves_width_range_and_complement():
    source = legacy(71)
    profiles = list(chart_menu(source,3))
    assert len(profiles)==4
    assert profiles[1][1]['left_weights'][:9] == (1,1,1,3,3,8,11,17,26)
    for _,chart in profiles:
        assert chart['variables']==18
        for side in ('left','right'):
            w = chart[side+'_weights']
            assert sum(w)==71 and chart[side+'_offset']==0
            reach = {0}
            for a in w:
                reach |= {u+a for u in reach}
            assert reach==set(range(72))

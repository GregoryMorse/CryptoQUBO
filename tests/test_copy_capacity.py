from itertools import combinations
from scripts.analyze_copy_capacity import copy_moments
from pathlib import Path
import json
from scripts.split_counted_state_digit import split_state_case,merged_Q2_faces


def features(word,width):
    bits=tuple(word>>i&1 for i in range(width))
    return (*bits,*(bits[i]*bits[j] for i in range(width) for j in range(i+1,width)),1)


def test_copy_moment_lift_is_not_confused_with_coefficient_pullback():
    n=3;weights=(2,-1,3,0,-2,1,4,-3)
    source=tuple(sum(v*features(w,n)[i] for w,v in enumerate(weights)) for i in range(7))
    for axes in ((),(0,),(1,),(0,0),(0,1)):
        labels=(*range(2),*axes,2);width=len(labels)
        expected=tuple(sum(v*features(sum(((w>>old)&1)<<j for j,old in enumerate(labels)),width)[i]
            for w,v in enumerate(weights)) for i in range(width*(width+1)//2+1))
        assert copy_moments(source,n,2,axes)==expected


def test_certified_copy_census_and_combined_faces_select_only_three_two_copy_layouts():
    data=json.loads((Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001/round426/copy_capacity.json').read_text())
    assert not data['census'][1]['not_excluded_by_trade_library']
    allowed={tuple(r['axes']) for r in data['census'][2]['not_excluded_by_trade_library']}
    assert allowed=={(2,18),(8,15),(8,18)}
    for axes,count in (((2,18),7),((8,15),4)):
        case=split_state_case(axes,source=data['source_trades'][0]['seed_source'])
        face=merged_Q2_faces(case,data)
        assert face['source_trade_count']==3 and len(face['fixed_coefficients'])==count
        assert all(abs(v)==2 for i,v in face['fixed_coefficients'])

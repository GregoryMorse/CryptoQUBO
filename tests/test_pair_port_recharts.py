from itertools import combinations
from scripts.rechart_collective_release_states import rechart_cases
from scripts.rechart_pair_zero_cells import chart_columns,descriptor_record
from scripts.rechart_pair_port_cells import port_hits,port_descriptor


def test_all_operand_pivots_port_screen_matches_complete_scalar_grammar():
    forms=((0,(1,1,-1,0,0)),(0,(0,0,1,1,-1)),(1,(-1,0,0,1,-1)))
    words=[w for w in range(32) if all(c+sum(a*(w>>i&1) for i,a in enumerate(row)) in (0,1) for c,row in forms)]
    base=dict(width=5,modulus=16,left_weights=(2,2,4,4,8),right_weights=(0,6,0,8,0),left_offset=1,right_offset=1,selected=words)
    columns=chart_columns(base,forms);expected=set();got=set()
    for pair in combinations(range(len(forms)),2):
        records,_=rechart_cases(base,tuple(forms[i] for i in pair),require_retirement=False)
        expected.update(r['id'] for r in records if r['case']['width']==base['width'] and r['target_counted_variables']<=15)
    for pair,pivots,count in port_hits(base,forms,maximum_counted=15):
        key,score,d=port_descriptor(base,forms,columns,pair,pivots)
        assert score==count and not d['retired_axes']
        got.add(descriptor_record(base,key,score,d)['id'])
    assert got==expected and got


def test_larger_transported_coefficients_are_explicit_opt_in_and_match_scalar_algebra():
    import pytest
    forms=((0,(1,3,-2,0)),(0,(0,1,1,-1)))
    words=[w for w in range(16) if all(c+sum(a*(w>>i&1) for i,a in enumerate(row)) in (0,1) for c,row in forms)]
    base=dict(width=4,modulus=16,left_weights=(2,4,6,8),right_weights=(0,4,0,8),left_offset=1,right_offset=1,selected=words)
    with pytest.raises(ValueError):list(port_hits(base,forms,maximum_counted=16,allow_retirement=True))
    columns=chart_columns(base,forms);expected,_=rechart_cases(base,forms,require_retirement=False)
    wanted={r['id'] for r in expected if r['target_counted_variables']<=16};got=set()
    for pair,pivots,count in port_hits(base,forms,maximum_counted=16,allow_retirement=True,maximum_root_coefficient=4):
        key,score,d=port_descriptor(base,forms,columns,pair,pivots,allow_retirement=True)
        assert score==count;got.add(descriptor_record(base,key,score,d)['id'])
    assert got==wanted

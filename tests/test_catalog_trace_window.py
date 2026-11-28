import numpy as np
from scripts.search_catalog_trace_window import catalog_folded_case,split_output_case
from scripts.compile_sector_trace_mobius_leaf import compile_leaf,verify_sector_witnesses
from scripts.search_free_orbit_fiber_rechart import copied_quality
from scripts.search_trace_relation_window import copied_norm_map


def test_catalog1024_fold_preserves_affine_offsets_and_complete_unit_coverage():
    case=catalog_folded_case(1024);p=case['problem']
    assert len(p['masks'])==11 and p['k']==5
    assert p['right_offset']==813 and p['trace_offset']==978
    assert len(case['selected'])==32
    leaf=compile_leaf(p)
    assert copied_quality(leaf)[0]==26
    assert verify_sector_witnesses(p,leaf)['unit_pairs']==512
    T,shift=copied_norm_map(11,5,0)
    assert max(2,max(abs(T@np.asarray(p['coefficients'])+shift)))==copied_quality(leaf)[1]


def test_all_catalog1024_output_splits_are_exposed_not_hidden_and_counted():
    base=catalog_folded_case(1024)
    for index in range(5,11):
        case=split_output_case(base,index);p=case['problem']
        assert all(case['weight_split']) and not p['right_weights'][-1]
        assert p['trace_weights'][-1]
        assert np.all(case['valid'][case['selected']])
        assert copied_quality(compile_leaf(p))[0]==27
        assert verify_sector_witnesses(p,compile_leaf(p))['unit_pairs']==512

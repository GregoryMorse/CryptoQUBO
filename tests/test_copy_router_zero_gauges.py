import numpy as np
import pytest
from scripts.search_copy_router_zero_gauges import body_gauge
from scripts.search_offset_routed_inverse_leaf import offset_geometry
from scripts.search_routed_copy_inverse_leaf import rows


def test_gauging_only_body_preserves_counted_offset_seed_and_true_unit_labels():
    case=offset_geometry(1024);old=case['unpinned_case'];A,B=case['offset_one_ports']
    word=next(w&((1<<A)-1) for w in case['selected'] if w&((1<<A)-1))
    changed=offset_geometry(1024,case['source'],gauge_override=old['verified_zero_origin_gauge']^word)
    assert tuple(changed['seed'])==tuple(body_gauge(case['seed'],word,A))
    samples=np.asarray(case['selected'],dtype=np.uint64)
    _,F,before=rows(case,samples)
    _,G,after=rows(changed,samples^np.uint64(word))
    assert not np.any(before) and not np.any(after)
    assert np.array_equal(F.astype(np.int64)@np.asarray(case['seed']),G.astype(np.int64)@np.asarray(changed['seed']))
    assert changed['width']==case['width'] and changed['offset_one_ports']==(A,B)


def test_body_gauge_rejects_flipping_or_omitting_counted_offset_ports():
    case=offset_geometry(1024);A,_=case['offset_one_ports']
    with pytest.raises(ValueError):body_gauge(case['seed'],1<<A,A)
    with pytest.raises(ValueError):body_gauge(case['seed'],0,A-1)

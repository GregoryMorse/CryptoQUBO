from itertools import combinations
import numpy as np
import pytest
from scripts.eighth_state_geometry import EIGHTH_AXES
from scripts.eighth_anchor_charts import anchor_layout,window_code,anchored_case
from scripts.search_counted_half_state_merges import contracted_case,complete_arithmetic_fibers
from scripts.search_routed_copy_inverse_leaf import rows


PROPOSALS=[p for size in (0,1,2) for p in combinations(EIGHTH_AXES,size)]


@pytest.mark.parametrize('anchors',PROPOSALS)
def test_all256_old_window_states_are_preserved_with_only_counted_outputs(anchors):
    roles,phase,flip=anchor_layout(anchors)
    assert len(roles)==3+len(anchors) and phase in range(4)
    assert sorted(r[0] for r in roles)==[r[0] for r in roles]
    for word in range(256):assert len(window_code(word,anchors))==3+len(anchors)


def test_every_anchor_chart_is_inside_complete_arithmetic_fibers():
    base=contracted_case()
    for anchors in PROPOSALS:
        case=anchored_case(base,anchors)
        groups=complete_arithmetic_fibers(case);pool={w for group in groups for w in group}
        assert case['width']<=15+len(anchors)
        assert len(case['selected'])==256 and set(case['selected'])<=pool
        assert not np.any(rows(case,case['selected'])[2])
        assert all(a or b for a,b in zip(case['left_weights'],case['right_weights']))
    both_odd=anchored_case(base,(10,14))
    assert both_odd['width']<17 and both_odd['state_chart_folding']['constants_removed']>=1


def test_removed_nonwindow_or_duplicate_hidden_anchors_are_not_allowed():
    for anchors in ((0,),(10,10),(10,11,13)):
        with pytest.raises(ValueError):anchor_layout(anchors)

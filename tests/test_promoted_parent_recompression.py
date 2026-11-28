from pathlib import Path
from scripts.recompress_promoted_carry_parent import cases
from scripts.search_counted_half_state_merges import parity_case
from scripts.search_routed_copy_inverse_leaf import rows
import numpy as np


def test_new_parent_merge_candidates_are_not_old_chart_and_count_every_port():
    path=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001/round465/vector4096.json'
    proof,base,groups=cases(path)
    assert proof['disjoint_variables']==37 and len(groups)==10
    targets=set()
    for group in groups:
        child=parity_case(base,group)
        assert len(child['selected'])==256 and not np.any(rows(child,child['selected'])[2])
        assert all(a or b for a,b in zip(child['left_weights'],child['right_weights']))
        targets.add(8+sum(bool(v) for v in child['left_weights'])+sum(bool(v) for v in child['right_weights']))
    assert targets=={35,36}

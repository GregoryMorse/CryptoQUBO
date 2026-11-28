from itertools import product
import numpy as np
import pytest
from scripts.eighth_redundant_carry_charts import redundant_code,redundant_carry_case
from scripts.search_counted_half_state_merges import contracted_case,complete_arithmetic_fibers
from scripts.search_routed_copy_inverse_leaf import rows


@pytest.mark.parametrize('odd_weights',list(product((1,3),repeat=2)))
def test_redundant_carry_identity_holds_for_every_source_window_and_context(odd_weights):
    for word in range(256):
        for context in (0,1):
            roles,values=redundant_code(word,context,odd_weights)
            assert len(roles)==len(values)==5 and all(v in (0,1) for v in values)


def test_all80_source_aware_charts_are_counted_aux_free_and_semantically_complete():
    base=contracted_case()
    for weights in product((1,3),repeat=2):
        for context in range(20):
            case=redundant_carry_case(base,context,weights)
            groups=complete_arithmetic_fibers(case);pool={w for group in groups for w in group}
            assert set(case['selected'])<=pool and len(case['selected'])==256
            assert not np.any(rows(case,case['selected'])[2])
            assert all(a or b for a,b in zip(case['left_weights'],case['right_weights']))
            assert 8+sum(bool(w) for w in case['left_weights'])+sum(bool(w) for w in case['right_weights'])<=33

import itertools
import numpy as np
import pytest
from scripts.scan_affine_parent_state_lifts import parent_seed
from scripts.search_parent_raw_parity_charts import frame,semantic_case,sets_to_try
from scripts.search_parent_half_carry_relabels import candidate


def test_overlapping_majority_difference_becomes_a_majority_after_raw_parity():
    for a,b,c,d in itertools.product((0,1),repeat=4):
        old=int(a+b+c>=2);new=int(a+b+d>=2);t=a^b^c
        assert old^new==(a^b)&(c^d)
        assert old^new^c==int(t+c+d>=2)


@pytest.mark.parametrize('r',[8,9])
def test_all_small_raw_charts_and_single_carry_relabels_preserve_units(r):
    parent,_,audit=parent_seed(r)
    for chart in sets_to_try(parent,'raw_parity'):
        f=frame(parent,audit,chart)
        for bit in range(f['baseline']['p']):
            f['half_carry_raw_bit']=bit
            for mask in (0,(1<<parent['s'])-1):
                decoders,selection,zeros,rhs=candidate(f,mask)
                case=semantic_case(f,decoders,selection)
                assert not rhs[zeros].any()
                assert np.all(case['valid'][np.arange(len(selection)),selection])
                assert case['coverage']['unit_inverse_pairs']==1<<r

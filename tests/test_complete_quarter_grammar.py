from itertools import product
import numpy as np
import pytest

from scripts.search_counted_half_state_merges import (
    contracted_case, quarter_window_cases, normalized_quarter_grammar, find_parity_cube_obstruction,
)
from scripts.search_routed_copy_inverse_leaf import rows


@pytest.fixture(scope='module')
def base():
    return contracted_case()


def test_normalization_covers_every_nonzero_left_quarter_weight_list():
    grammar=set(normalized_quarter_grammar())
    assert len(grammar)==32
    for width in (2,3,4):
        for old_weights in product((1,2,3),repeat=width):
            values={sum(w*(word >> i & 1) for i,w in enumerate(old_weights)) % 4 for word in range(1 << width)}
            if values!=set(range(4)):
                continue
            normalized=tuple(1 if w==3 else w for w in old_weights)
            flips=sum(1 << i for i,w in enumerate(old_weights) if w==3)
            for phase in range(4):
                new_phase=(phase+3*sum(w==3 for w in old_weights)) % 4
                assert (tuple(sorted(normalized)),new_phase) in grammar
                for word in range(1 << width):
                    before=(phase+sum(w*(word >> i & 1) for i,w in enumerate(old_weights))) % 4
                    after=(new_phase+sum(w*((word^flips) >> i & 1) for i,w in enumerate(normalized))) % 4
                    assert before==after


@pytest.mark.parametrize('digits,phase',list(normalized_quarter_grammar()))
def test_every_normalized_affine_phase_preserves_all_source_prefixes(base,digits,phase):
    case=next(quarter_window_cases(base,digits,affine_phase=phase))
    assert len(case['selected'])==256
    assert not np.any(rows(case,case['selected'])[2])
    assert case['left_offset']==(base['left_offset']+1024*phase) % 4096
    for residue,word in enumerate(case['quarter_code']):
        assert (phase+sum(w*(word >> i & 1) for i,w in enumerate(digits))) % 4==residue


def test_missing_residue_or_invalid_phase_is_rejected(base):
    for digits,phase in (((1,1),0),((2,2,2),0),((1,1,2),4),((1,3,2),0)):
        with pytest.raises(ValueError):
            list(quarter_window_cases(base,digits,affine_phase=phase))


def test_exact_filter_does_not_reject_the_known_feasible_parent(base):
    assert find_parity_cube_obstruction(base) is None

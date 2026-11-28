import pytest
import itertools
from compiler.fixed_cell_portfolio import validate_selection
from scripts.build_six_cell_parent_portfolio import span_key


def test_exact_set_validation_rejects_duplicates_wrong_syndromes_and_bad_indices():
    data=dict(codes=[1,2,3,4],target=0)
    assert validate_selection(data,[0,1,2],3)
    for selected in ([0,0,1],[0,1,3],[0,1,9]):
        with pytest.raises(ValueError):
            validate_selection(data,selected,3)


def test_logged_subspace_key_is_order_independent_but_not_used_to_prune_charts():
    values=[0b101,0b011,0b110]
    keys={span_key(v) for v in itertools.permutations(values)}
    assert len(keys)==1
    assert span_key([0b101,0b011])==next(iter(keys))
    assert span_key([0b101])!=next(iter(keys))

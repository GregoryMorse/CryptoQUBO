import numpy as np
import pytest
from scripts.search_dyadic_eighth_window import eighth_geometry
from scripts.search_dyadic_quarter_window import selected_chart
from scripts.search_free_parent_semantic_cell import dyadic_case


@pytest.mark.parametrize('layout',['eighth_dyadic','eighth_mixed'])
@pytest.mark.parametrize('offset',range(8))
def test_eighth_digit_labels_are_exact_inverse_residues(layout,offset):
    case=eighth_geometry(layout,offset)
    assert case['n']==19 and case['parent_count']==7
    assert len(case['left'])==len(case['right'])==22
    assert case['left_offset']==1+512*offset
    assert all(len(v)==2 for v in case['options'].values())
    _,words,matrix=selected_chart(case,{g:0 for g in case['options']})
    assert matrix.shape==(256,191) and len(set(map(int,words)))==256
    if layout=='eighth_mixed':assert case['permutation_gauge_key'] is None


def test_widened_window_control_is_identical_to_the_known_full_chart():
    case=eighth_geometry('control');source=dyadic_case('original')
    _,words,zeros=selected_chart(case,{g:0 for g in case['options']})
    expected=sum((source['initial']>>i&1)<<(8+i) for i in range(12))+np.arange(256)
    assert np.array_equal(words,expected)
    q=np.asarray(source['known_coefficients'])
    assert not np.any(zeros@q)
    assert np.all(case['matrix']@q>=case['threshold'])

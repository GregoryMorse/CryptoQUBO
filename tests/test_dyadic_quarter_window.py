import numpy as np
import pytest
from scripts.search_dyadic_quarter_window import quarter_geometry,selected_chart
from scripts.search_free_parent_semantic_cell import dyadic_case


@pytest.mark.parametrize('layout',['quarter_quarter_half','three_quarters'])
@pytest.mark.parametrize('offset',range(4))
def test_all_group_signatures_and_affine_offsets_match_inverse_semantics(layout,offset):
    case=quarter_geometry(layout,offset)
    assert case['n']==19 and set(map(int,case['group']))==set(range(16))
    assert case['left_offset']==1+offset*1024
    selection={g:0 for g in range(16)}
    codes,words,matrix=selected_chart(case,selection)
    assert len(set(map(int,words)))==256 and matrix.shape==(256,191)
    for g,options in case['options'].items():
        assert len(options)==(2 if layout=='quarter_quarter_half' else (3 if case['labels'][g] in (1,2) else 1))


def test_source_positive_control_has_known_full_integer_point():
    case=quarter_geometry('control');q=np.asarray(dyadic_case('original')['known_coefficients'])
    _,_,zeros=selected_chart(case,{g:0 for g in range(16)})
    assert not np.any(zeros@q)
    assert np.all(case['matrix']@q>=case['threshold'])


@pytest.mark.parametrize('layout',['quarter_quarter_half','three_quarters','control'])
def test_raw_selector_contains_every_signature_chart_and_known_control(layout):
    case=quarter_geometry(layout,granularity='raw')
    assert len(case['options'])==256
    codes,words,zeros=selected_chart(case,{g:0 for g in case['options']})
    grouped=quarter_geometry(layout)
    _,old_words,_=selected_chart(grouped,{g:0 for g in grouped['options']})
    assert np.array_equal(words,old_words)
    if layout=='control':
        q=np.asarray(dyadic_case('original')['known_coefficients'])
        assert not np.any(zeros@q)


def test_raw_selectors_really_allow_distinct_choices_within_one_old_signature():
    case=quarter_geometry(granularity='raw')
    selection={key:0 for key in case['options']}
    signature=int(case['group'][0]);rows=np.flatnonzero(case['group']==signature)
    assert len(rows)>1
    selection[int(rows[0])]=1
    codes,words,_=selected_chart(case,selection)
    assert codes[rows[0]]!=codes[rows[1]]
    assert len(set(map(int,words)))==256


@pytest.mark.parametrize('node',range(16))
def test_context_refinement_is_derived_from_an_existing_signal_without_extra_ports(node):
    case=quarter_geometry(granularity='context',context_nodes=(node,))
    assert case['n']==19 and 16<=len(case['options'])<=32
    assert np.array_equal(case['selector_keys']>>4,case['parents'][:,node])
    assert np.array_equal(case['selector_keys']&15,case['group'])
    _,words,_=selected_chart(case,{g:0 for g in case['options']})
    assert len(set(map(int,words)))==256


def test_context_control_preserves_the_source_point_and_rejects_ignored_context():
    case=quarter_geometry('control',granularity='context',context_nodes=(8,))
    _,_,zeros=selected_chart(case,{g:0 for g in case['options']})
    assert not np.any(zeros@np.asarray(dyadic_case('original')['known_coefficients']))
    with pytest.raises(ValueError):quarter_geometry(granularity='context')

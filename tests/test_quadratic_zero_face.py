import copy
import pytest
from scripts.diagnose_quadratic_zero_face import analyze,replay,cut_rows


def test_four_bit_full_cube_has_exact_dependencies_for_every_antipodal_pair():
    selected=list(range(16));report=analyze(selected,4)
    assert report['exact_even_rank']==7 and report['exact_relation_rank']==1
    assert replay(selected,report)['exactly_redundant']==8
    bad=copy.deepcopy(report);bad['integer_row_relations'][0][0]+=1
    with pytest.raises(ValueError):replay(selected,bad)
    bad=copy.deepcopy(report);bad['spin_rank_witnesses'][0]['integer_determinant']+=1
    with pytest.raises(ValueError):replay(selected,bad)


def test_three_bit_cube_pairs_are_independent_but_no_inequality_feasibility_is_claimed():
    report=analyze(list(range(8)),3)
    assert report['exact_even_rank']==4 and report['exact_relation_rank']==0
    assert report['independent_replay']['nonredundant_at_zero_equality_level']==4
    assert report['independent_replay']['quadratic_feasibility_or_compiler_NOT_claimed']


def test_missing_complement_or_duplicate_zero_is_rejected():
    for selected in ([0,1,2],[0,0,15]):
        with pytest.raises(ValueError):cut_rows(selected,4)

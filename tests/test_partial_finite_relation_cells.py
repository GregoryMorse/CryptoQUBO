import pytest
from compiler.finite_relation_cells import FiniteRelationCellCatalog


def test_partial_AND_is_cheaper_than_imposing_all_wrong_outputs():
    catalog=FiniteRelationCellCatalog();good=sum(1<<w for w in(0,1,2,7))
    partial=catalog.synthesize_partial(good,1<<3,3)
    full=catalog.synthesize(good,3)
    assert partial['status']=='verified'and partial['maxQ']==1
    assert full['status']=='verified'and full['maxQ']==3
    assert partial['zero_truth_mask']&good==good


def test_partial_XOR_and_disjointness_are_not_silently_relaxed():
    catalog=FiniteRelationCellCatalog();good=sum(1<<w for w in(0,3,5,6))
    result=catalog.synthesize_partial(good,1<<4,3)
    assert result['status']=='published-complete-catalog-infeasible'
    assert result['global_infeasibility_depends_on_published_facet_completeness']
    with pytest.raises(ValueError):catalog.synthesize_partial(1,1,3)
    assert catalog.synthesize_partial(0,255,3)['coefficients']==(0,0,0,0,0,0,1)
    assert catalog.synthesize_partial(255,0,3)['coefficients']==(0,)*7

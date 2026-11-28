from pathlib import Path
import json
from compiler.finite_relation_cells import FiniteRelationCellCatalog


def test_published_cells_have_the_correct_lower_arity_counts_and_solver_free_controls():
    catalog=FiniteRelationCellCatalog()
    assert [len(catalog.cells(n)[0])for n in range(1,7)]==[2,4,16,56,368,116764]
    eq=catalog.synthesize((1<<0)|(1<<3),2)
    assert eq['status']=='verified'and eq['auxiliaries']==0 and eq['maxQ']==2
    # Three inputs and output y=AND3;all eight correct rows required.
    mask=sum(1<<(x+((x==7)<<3))for x in range(8))
    assert catalog.synthesize(mask,4)['status']=='published-complete-catalog-infeasible'


def test_nonroot_maxQ1_relations_are_constructed_without_a_solver_or_auxiliaries():
    catalog=FiniteRelationCellCatalog();data=json.loads(Path('compiler/data/six_coordinate_relation_cells.json').read_text())
    for entry in data['entries']:
        if entry['family']not in(6,8):continue
        mask=sum(1<<w for w in entry['zero_patterns']);result=catalog.synthesize(mask,6)
        assert result['status']=='verified'and result['maxQ']==1 and result['auxiliaries']==0
        assert result['coefficients']==tuple(entry['coefficients'])


def test_constant_relations_are_exact_and_do_not_require_a_facet():
    catalog=FiniteRelationCellCatalog()
    assert catalog.synthesize(0,3)['coefficients']==(0,0,0,0,0,0,1)
    assert catalog.synthesize(255,3)['coefficients']==(0,)*7


def test_compiler_data_is_present_and_included_in_package_configuration():
    package_data=Path('pyproject.toml').read_text().split('[tool.setuptools.package-data]',1)[1]
    assert 'compiler = ['in package_data and 'data/*.npz'in package_data and 'data/*.json'in package_data
    assert Path('compiler/data/six_coordinate_facets.npz').is_file()

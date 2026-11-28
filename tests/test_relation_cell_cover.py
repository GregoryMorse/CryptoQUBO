import pytest
from compiler.relation_cell_cover import templates,synthesize,unit_fibers,cell_polynomial
from compiler.finite_inverse_cells import pentagon_inverse13_leaf
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint


def test_all_primitive_relations_are_nonnegative_and_have_the_claimed_ground_state_counts():
    counts={'fixed_literal':1,'binary_clause':3,'equality2':2,'NAE3':6,'AND2_output':4,
        'MAJ3_output':8,'half_adder':4,'pentagon5':12,'full_adder':8}
    expected={1:2,2:6,3:28,4:224,5:512}
    for arity in (1,2,3,4,5):
        assert sum(row[3]for row in templates(arity))==expected[arity]
        for kind,q,zeros,phases in templates(arity):assert len(zeros)==counts[kind]


def test_direct_synthesis_recovers_the_pentagon_without_any_solver_or_new_variable():
    source=pentagon_inverse13_leaf();result=synthesize(source,seconds=5)
    assert result['candidate']is not None and result['network_cells']==1
    assert result['candidate']['auxiliary_bits']==0 and not result['solver_used']
    assert inverse_leaf_fingerprint(result['candidate'])==inverse_leaf_fingerprint(source)
    assert result['candidate']['relation_cell_network'][0]['kind']=='pentagon5'


def test_AND_only_library_obstruction_is_not_general_QUBO_infeasibility():
    source=pentagon_inverse13_leaf();result=synthesize(source,seconds=5,kinds=('AND2_output',))
    assert result['library_enumeration_complete'] and result['retained_cells']==0
    assert result['status']=='exact_obstruction_for_THIS_frustration_free_primitive_library'
    assert result['general_QUBO_infeasibility_NOT_claimed'] and result['candidate']is None


def test_free_affine_inverse_five_needs_no_cells_and_keeps_all_unit_witnesses():
    chart=dict(modulus=5,target=1,variables=2,auxiliary_bits=0,source_variables=4,
        left_offset=1,right_offset=1,left_weights=[1,2],right_weights=[2,1])
    groups,valid=unit_fibers(chart);assert len(groups)==4 and valid==15
    result=synthesize(chart)
    assert result['network_cells']==0 and not any(result['candidate']['coefficients'])


def test_incomplete_or_hidden_coordinate_charts_are_rejected():
    chart=dict(modulus=5,target=1,variables=2,left_offset=1,right_offset=1,
        left_weights=[0,1],right_weights=[0,2])
    with pytest.raises(ValueError,match='hidden'):unit_fibers(chart)
    chart['left_weights']=[1,1];chart['right_weights']=[1,1]
    with pytest.raises(ValueError,match='every unit'):unit_fibers(chart)


def test_coefficient_resynthesis_does_not_keep_a_stale_cell_energy_identity():
    from scripts.probe_small_NAE_merge_charts import chart_for_new_separator
    source=synthesize(pentagon_inverse13_leaf(),seconds=5)['candidate']
    chart=chart_for_new_separator(source)
    assert 'relation_cell_network'in source and 'relation_cell_network'not in chart
    assert chart['source_relation_cell_network_before_new_separator']==source['relation_cell_network']
    assert chart['source_relation_cell_network_is_NOT_a_current_polynomial_claim']

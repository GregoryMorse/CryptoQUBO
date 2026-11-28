import pytest
from scripts.search_aggregate_inverse_radix import aggregate_case, known_small_source, embed
from scripts.search_free_parent_semantic_cell import exact_audit
from scripts.disjoint_shared_inverse_leaf import (
    disjoint_affine_record, compile_finite_disjoint_leaf, compile_copy_compositional_leaf,
)
from scripts.wrap_affine_unit_leaf import exact_sparse_affine_audit


@pytest.mark.parametrize('r', [7, 8])
def test_copy_bridge_preserves_all_unit_pairs_without_hidden_auxiliaries(r):
    case = aggregate_case(r, ())
    q = known_small_source(case)
    leaf = embed(case, q, exact_audit(case, q))
    affine = disjoint_affine_record(leaf)
    audit = exact_sparse_affine_audit(affine)
    assert audit['covered_semantics'] == 1 << (r-1)
    assert len(affine['copy_pairs']) == r-1
    wrapped = compile_finite_disjoint_leaf(leaf)
    assert wrapped['verification']['covered_semantics'] == 1 << (r-1)
    assert wrapped['auxiliary_bits'] == 0
    assert wrapped['existing_variables'] == case['legacy_variables']
    composed = compile_copy_compositional_leaf(leaf)
    assert composed['coefficients'] == wrapped['coefficients']
    assert composed['verification']['all_zero_words'] == wrapped['verification']['all_zero_words']


def test_copy_bridge_rejects_hidden_auxiliary():
    case = aggregate_case(7, ())
    q = known_small_source(case)
    leaf = embed(case, q, exact_audit(case, q))
    leaf['auxiliary_bits'] = 1
    with pytest.raises(ValueError):
        disjoint_affine_record(leaf)


def test4096_copy_coverage_uses_residue_dp_not_exponential_side_features():
    from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
    result=compile_copy_compositional_leaf(compile_shared_inverse_leaf(4096))
    assert result['existing_variables']==36 and result['auxiliary_bits']==0
    assert len(result['left_basis'])==24
    proof=result['verification']
    assert proof['source_shared_cube']['complete_cube_assignments']==1<<23
    assert proof['covered_semantics']==2048 and proof['assignments']==1<<36
    assert proof['copy_contraction_coefficientwise_verified']
    assert proof['all_four_added_port_restrictions_coefficientwise_verified']
    assert proof['full_residue_interface_method']=='exact_subset_sum_residue_dynamic_program'
    assert not proof['complete_side_feature_matrix_allocated']

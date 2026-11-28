import numpy as np
import os
import pytest

from scripts.synthesize_grouped_relation_cells import (
    variable_masks,allowed_cell_mask,coefficients_for_cell,synthesize,catalog_source,balanced_cell_lift)
from scripts.synthesize_grouped_relation_cells import mask_words,forbid_matrix,exact_grouped_cell_cover,pin_universal_cells,sat_grouped_cell_cover
from scripts.polish_cached_modular_leaf import lifted_qubo_features
from scripts.probe_balanced_prime_power_leaves import ternary_inverse_base_case


@pytest.mark.parametrize('kind,indices,flips',[
    ('copy',(0,5),(0,1)),
    ('nae3',(1,2,4),(0,0,1)),
    ('mid5',(0,1,2,4,5),(0,1,0,1,0)),
    ('and',(3,1,5),(0,0,0)),
    ('and',(3,1,5),(1,0,1)),
    ('and',(3,1,5),(1,1,1)),
    ('maj',(0,2,5,1),(0,1,0,1)),
    ('maj',(0,2,5,1),(1,1,1,1)),
    ('full_adder',(0,1,2,4,5),(0,1,0,1,1)),
    ('full_adder',(0,1,2,4,5),(1,1,1,1,1)),
    ('mid7',(0,1,2,3,4,5,6),(0,1,0,1,0,0,1)),
])
def test_bitset_primitive_is_exactly_the_zero_set_of_its_nonnegative_integer_polynomial(kind,indices,flips):
    width = max(indices)+1
    words = np.arange(1 << width,dtype=np.uint64)
    bits = ((words[:,None] >> np.arange(width,dtype=np.uint64)) & 1).astype(np.int8)
    features = lifted_qubo_features(bits,width,dtype=np.int8)
    q = np.asarray(coefficients_for_cell(width,kind,indices,flips),dtype=np.int64)
    energy = features @ q
    allowed = allowed_cell_mask(kind,indices,flips,variable_masks(width,words),(1 << len(words))-1)
    assert np.all(energy >= 0)
    assert [word for word in range(len(words)) if allowed >> word & 1] == list(np.flatnonzero(energy == 0))


def test_grouped_cell_control_compiles_without_a_coefficient_solver():
    report = synthesize(ternary_inverse_base_case(1),seconds=2)
    assert report['status'] == 'sat'
    certificate = report['certificates'][0]
    assert certificate['auxiliary_bits'] == 0
    assert certificate['coefficient_solver_used'] is False
    assert certificate['verification']['covered_semantics'] == 2
    assert certificate['verification']['minimum_invalid_energy'] >= 1


def test_catalog_sources_include_the_metrics_needed_by_the_verified_input_loader():
    source = catalog_source(3)
    assert source['max_abs_coefficient'] == max(map(abs,source['coefficients']))
    assert synthesize(source,seconds=2)['status'] == 'sat'


def test_balanced_cell_parent_lift_checks_every_semantic_group_without_preserving_wrong_offsets():
    parent = synthesize(ternary_inverse_base_case(1),seconds=2)
    p,left,right,terms = balanced_cell_lift(parent,3,2)
    assert p == 9 and len(left) == len(right) == 4 and terms
    result = synthesize(parent,seconds=2,balanced_lift=(3,2))
    assert result['inherited_parent_semantic_coverage_verified'] is True
    assert result['inherited_parent_cell_count'] > 0
    assert result['status'] == 'sat'
    assert result['certificates'][0]['verification']['covered_semantics'] == 6


def test_collective_parent_replacement_keeps_the_verified_radix_but_not_its_fixed_chart():
    parent = synthesize(ternary_inverse_base_case(1),seconds=2)
    result = synthesize(parent,seconds=2,balanced_lift=(3,2),unpin_parent=True)
    assert result['collective_parent_cell_replacement'] is True
    assert result['inherited_parent_cell_count'] == 0
    assert result['available_verified_parent_cell_count'] > 0
    assert result['status'] == 'sat'
    assert result['certificates'][0]['verification']['covered_semantics'] == 6


def test_sparse_selected_bitset_matrix_matches_independent_integer_membership():
    masks = [(1 << 1000) | (1 << 7) | 1,(1 << 999) | (1 << 63)]
    words = [0,1,7,63,999,1000,1001]
    expected = [[1-(mask >> word & 1) for mask in masks] for word in words]
    assert np.array_equal(forbid_matrix(masks,words,1024),expected)
    assert mask_words(masks[0]) == [0,7,1000]
    assert mask_words(masks[0],2) == [0,7]


def test_universal_cell_quotient_never_pins_a_representative_choice():
    # First relation holds on BOTH valid words; second would discard one.
    cells = [('copy',(0,1),(0,0),3,0b0110),('copy',(1,2),(0,0),1,0b0010)]
    reduced,locked,remaining,report = pin_universal_cells(cells,0,15,3,0b0110,64)
    assert locked == 1 and remaining == 0b0110
    assert reduced[0] == cells[0]
    assert report['preserves_every_inherited_valid_raw_representative'] is True
    assert report['automatically_pinned_universal_cells'] == 1


def test_square_catalog_loader_reuses_radices_not_old_state_functions():
    source = catalog_source(29,mode='square')
    assert source['status'] == 'radix_only' and source['source_auxiliaries_discarded'] == 1
    assert 'coefficients' not in source
    assert len(source['left_basis'])+len(source['right_basis']) == 12


def test_square_cells_require_one_zero_for_every_input_not_every_output_codeword():
    source = dict(status='radix_only',mode='square',modulus=3,target=-1,
                  left_basis=(1,1),right_basis=(1,))
    result = synthesize(source,seconds=2)
    assert result['status'] == 'sat' and result['semantic_fibers'] == 3
    certificate = result['certificates'][0]
    assert certificate['mode'] == 'square' and certificate['auxiliary_bits'] == 0
    assert certificate['verification']['covered_semantics'] == 3


def test_product_radix_only_sources_count_nonunit_target_groups_correctly():
    source = dict(status='radix_only',mode='product',modulus=9,target=3,
                  left_basis=(8,1,6,3),right_basis=(8,1,6,3))
    result = synthesize(source,seconds=.2)
    assert result['mode'] == 'product' and result['target'] == 3
    assert result['semantic_fibers'] == 12
    if result['status'] == 'sat':
        assert result['certificates'][0]['verification']['covered_semantics'] == 12


@pytest.mark.skipif(os.environ.get('CRYPTOQUBO_LICENSED_TESTS') != '1',reason='explicit licensed-server opt-in')
def test_exact_cell_cover_uses_integer_bitsets_and_preserves_every_semantic_group():
    import time
    universe = (1 << 16)-1
    masks = variable_masks(4,np.arange(16,dtype=np.uint64))
    first = allowed_cell_mask('copy',(0,1),(0,0),masks,universe)
    second = allowed_cell_mask('copy',(2,3),(0,0),masks,universe)
    valid = first & second
    words = mask_words(valid)
    compact_masks = variable_masks(4,words)
    compact_universe = (1 << len(words))-1
    cells = [(kind,indices,flips,allowed_cell_mask(kind,indices,flips,compact_masks,compact_universe),full)
             for kind,indices,flips,full in [('copy',(0,1),(0,0),first),('copy',(2,3),(0,0),second)]]
    chosen,report = exact_grouped_cell_cover(cells,0,universe,compact_universe,valid,
        [1 << index for index in range(len(words))],16,time.monotonic()+10,2,threads=1)
    assert set(chosen) == {0,1}
    assert report['status'] == 'complete_exact_cell_cover'
    assert report['history'][-1]['invalid_zero_states'] == 0


def test_native_sat_cell_cover_preserves_groups_without_qubo_auxiliaries():
    pytest.importorskip('pysat.solvers')
    import time
    universe = (1 << 16)-1
    masks = variable_masks(4,np.arange(16,dtype=np.uint64))
    first = allowed_cell_mask('copy',(0,1),(0,0),masks,universe)
    second = allowed_cell_mask('copy',(2,3),(0,0),masks,universe)
    valid = first & second
    words = mask_words(valid)
    compact_masks = variable_masks(4,words)
    compact_universe = (1 << len(words))-1
    cells = [(kind,indices,flips,allowed_cell_mask(kind,indices,flips,compact_masks,compact_universe),full)
             for kind,indices,flips,full in [('copy',(0,1),(0,0),first),('copy',(2,3),(0,0),second)]]
    chosen,report = sat_grouped_cell_cover(cells,0,universe,compact_universe,valid,
        [1 << index for index in range(len(words))],16,time.monotonic()+10,2)
    assert set(chosen) == {0,1}
    assert report['status'] == 'complete_exact_cell_cover'
    assert report['coefficient_solver_used'] is False


def test_native_sat_distinguishes_individual_cell_compatibility_from_joint_group_coverage():
    pytest.importorskip('pysat.solvers')
    import time
    # Each cell preserves a representative of the one semantic group.
    # Both cells are needed to remove invalid words 0/3, but together they
    # remove BOTH valid representatives 1/2. Alphabet census alone misses it.
    cells = [('test',(0,),(0,),1,0b0011),('test',(0,),(0,),2,0b1100)]
    chosen,report = sat_grouped_cell_cover(cells,0,15,3,0b0110,[3],4,time.monotonic()+10,2)
    assert chosen is None
    assert report['status'] == 'restricted_cell_alphabet_sat_unsat'

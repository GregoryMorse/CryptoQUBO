import numpy as np
import pytest

from scripts.synthesize_conditioned_balanced_cell_lift import (
    lift_parent_zero_words,prepare_conditioned_lift,lift_parent_quadratic)
from scripts.synthesize_grouped_relation_cells import synthesize,coefficients_for_cell
from scripts.probe_balanced_prime_power_leaves import ternary_inverse_base_case
from scripts.polish_cached_modular_leaf import lifted_qubo_features


def test_cartesian_conditioned_word_lift_retains_every_raw_parent_zero_and_every_completion():
    actual = lift_parent_zero_words([1,7],2,3)
    expected = sorted((word & 3) | ((word >> 2) << 3) | (left << 2) | (right << 5)
                      for word in (1,7) for left in range(2) for right in range(2))
    assert actual.tolist() == expected
    with pytest.raises(ValueError):
        lift_parent_zero_words([1,1],2,3)


def test_conditioned_domain_is_exactly_the_full_cube_zero_set_of_the_inherited_polynomial():
    parent = synthesize(ternary_inverse_base_case(1),seconds=2)
    p,basis,terms,words,valid,_masks,groups,metadata = prepare_conditioned_lift(parent,3,2)
    all_words = np.arange(1 << (2*len(basis)),dtype=np.uint64)
    bits = ((all_words[:,None] >> np.arange(2*len(basis),dtype=np.uint64)) & 1).astype(np.int8)
    features = lifted_qubo_features(bits,2*len(basis),dtype=np.int8)
    q = np.sum([coefficients_for_cell(2*len(basis),*term) for term in terms],axis=0)
    energy = features @ q
    assert words.tolist() == list(np.flatnonzero(energy == 0))
    assert np.all(energy >= 0)
    assert p == 9 and metadata['missing_semantics'] == [] and len(groups) == 6
    assert metadata['whole_parent_zero_set_retained'] is True


def test_81_to_243_preparation_uses_960_rows_not_a_million_word_cell_table():
    p,basis,terms,words,valid,_masks,groups,metadata = prepare_conditioned_lift(
        ternary_inverse_base_case(4),3,5)
    assert p == 243 and len(basis) == 10 and len(terms) == 19
    assert len(words) == 960 and metadata['full_cube_assignments'] == 1048576
    assert len(groups) == 162 and metadata['missing_semantics'] == []
    assert metadata['parent_zero_states'] == 60


def test_conditioned_source_must_reconstruct_the_exact_parent_polynomial():
    parent = synthesize(ternary_inverse_base_case(1),seconds=2)
    parent['certificates'][0]['cell_terms'][0]['flips'][0] ^= 1
    with pytest.raises(ValueError,match='decomposition'):
        prepare_conditioned_lift(parent,3,2)


def test_freeing_parent_cell_retains_original_zeros_and_enlarges_conditional_domain():
    parent = synthesize(ternary_inverse_base_case(1),seconds=2)
    original = prepare_conditioned_lift(parent,3,2)
    relaxed = prepare_conditioned_lift(parent,3,2,(0,))
    assert set(original[3]) <= set(relaxed[3])
    assert len(relaxed[3]) > len(original[3])
    assert relaxed[-1]['missing_semantics'] == []
    assert relaxed[-1]['dropped_parent_cell_indices'] == (0,)
    with pytest.raises(ValueError,match='distinct'):
        prepare_conditioned_lift(parent,3,2,(0,0))


def test_two_level_parent_lift_retains_all_high_digit_combinations():
    prepared = prepare_conditioned_lift(ternary_inverse_base_case(3),3,5)
    assert prepared[-1]['parent_modulus'] == 27
    assert prepared[-1]['conditioned_assignments'] == 18*256
    assert prepared[-1]['covered_semantics'] == 162
    with pytest.raises(ValueError,match='base'):
        prepare_conditioned_lift(ternary_inverse_base_case(3),1,5)


def test_arbitrary_verified_quadratic_parent_needs_no_gadget_decomposition():
    parent = ternary_inverse_base_case(1)
    prepared = prepare_conditioned_lift(parent,3,2,allow_quadratic_parent=True)
    width = prepared[-1]['variables']
    words = np.arange(1 << width,dtype=np.uint64)
    bits = ((words[:,None] >> np.arange(width,dtype=np.uint64)) & 1).astype(np.int8)
    q = lift_parent_quadratic(parent['coefficients'],2,4)
    energy = lifted_qubo_features(bits,width,dtype=np.int8) @ q
    assert prepared[3].tolist() == list(np.flatnonzero(energy == 0))
    assert prepared[-1]['quadratic_parent_without_cell_decomposition'] is True
    with pytest.raises(ValueError):
        prepare_conditioned_lift(parent,3,2)

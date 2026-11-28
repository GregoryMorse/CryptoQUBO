import numpy as np
import pytest
import json

from scripts.probe_balanced_prime_power_leaves import (
    balanced_digit_weights,balanced_prime_power_basis,zero_field_equalities,ternary_inverse_base_case,parent_seed,
    balanced_interval_extension,negation_offset)
from scripts.polish_streaming_fixed_leaf import side_residues
from scripts.search_lifted_square_energy_descent import state_table
from scripts.polish_cached_modular_leaf import lifted_qubo_features


@pytest.mark.parametrize('base,exponent',[(3,1),(3,2),(3,3),(3,4),(5,2),(5,3),(7,2),(11,2)])
def test_balanced_radix_compiler_covers_all_residues_and_complement_is_negation(base,exponent):
    p = base**exponent
    basis = balanced_prime_power_basis(base,exponent)
    values = side_residues(basis,p)
    assert set(map(int,values)) == set(range(p)) and sum(basis) % p == 0
    assert np.all((values+values[::-1]) % p == 0)
    assert len(balanced_digit_weights(base)) == (base-1).bit_length()


@pytest.mark.parametrize('exponent',[1,2])
def test_direct_ternary_inverse_base_cases_are_sparse_zero_field_maxq2(exponent):
    c = ternary_inverse_base_case(exponent)
    q = np.asarray(c['coefficients'])
    assert c['max_abs_coefficient'] == 2
    assert c['verification']['covered_semantics'] == (2 if exponent == 1 else 6)
    assert np.all(zero_field_equalities(4*exponent) @ q == 0)
    _bits,matrix,margins,groups = state_table(3**exponent,c['left_basis'],c['right_basis'],0,'product',1)
    energies = matrix @ q
    assert np.all(energies >= margins) and all(energies[group].min() == 0 for group in groups)
    if exponent == 2:
        assert c['nonzero_coefficients'] == 16
    with pytest.raises(ValueError):
        ternary_inverse_base_case(5)


def test_third_ternary_width_is_a_solver_free_integer_cell_sum_not_an_extrapolation():
    c = ternary_inverse_base_case(3)
    assert c['max_abs_coefficient'] == 3 and c['nonzero_coefficients'] == 45
    assert c['coefficient_l1'] == 69 and c['primitive_cell_count'] == 11
    assert c['verification']['covered_semantics'] == 18
    assert c['verification']['zero_states'] == 18
    assert c['verification']['minimum_invalid_energy'] == 1
    assert np.all(zero_field_equalities(12) @ np.asarray(c['coefficients']) == 0)
    assert c['uniform_recurrence_proved'] is False


def test_fourth_ternary_width_reconstructs_the_complete_sparse_integer_catalog_certificate():
    c = ternary_inverse_base_case(4)
    assert c['max_abs_coefficient'] == 7 and c['nonzero_coefficients'] == 86
    assert c['coefficient_l1'] == 228 and c['primitive_cell_count'] == 19
    assert c['auxiliary_bits'] == 0 and len(c['left_basis'])+len(c['right_basis']) == 16
    assert c['verification']['covered_semantics'] == 54 and c['verification']['zero_states'] == 60
    assert c['verification']['minimum_invalid_energy'] == 1
    assert c['coefficient_solver_used'] is False and c['structural_solver_used'] is False
    assert np.all(zero_field_equalities(16) @ np.asarray(c['coefficients']) == 0)
    assert c['uniform_recurrence_proved'] is False


def test_product_semantic_groups_are_units_not_one_group_per_residue():
    basis = balanced_prime_power_basis(3,2)
    _bits,_matrix,_margins,groups = state_table(9,basis,basis,0,'product',1)
    assert len(groups) == 6


def test_inherited_balanced_parent_is_a_priority_not_a_new_separator(tmp_path):
    path = tmp_path / 'parent.json'
    path.write_text(json.dumps(ternary_inverse_base_case(1)))
    basis = balanced_prime_power_basis(3,2)
    bits,_matrix,margins,_groups = state_table(9,basis,basis,0,'product',1)
    energy = parent_seed(bits,9,basis,'product',path)
    # A mod-3 leaf accepts pairs invalid modulo 9. It cannot be promoted here.
    assert np.any(energy < margins)
    with pytest.raises(ValueError):
        parent_seed(bits,9,basis,'square',path)


@pytest.mark.parametrize('base,exponent',[(3,1),(3,2),(3,3),(5,1),(7,1),(13,1),(17,1),(19,1)])
def test_two_port_interval_extension_covers_every_target_in_its_exact_band(base,exponent):
    q = base**exponent
    for p in range(q,6*q+1):
        basis = balanced_interval_extension(base,exponent,p)
        assert set(map(int,side_residues(basis,p))) == set(range(p))
    with pytest.raises(ValueError):
        balanced_interval_extension(base,exponent,6*q+1)


def test_overlapping_low_band_has_the_claimed_integer_interval():
    for p in range(9,37):
        weights = (*balanced_digit_weights(3),*(3*w for w in balanced_digit_weights(3)),-9,p-18)
        sums = {sum(w for bit,w in enumerate(weights) if word >> bit & 1) for word in range(64)}
        assert sums == set(range(min(sums),max(sums)+1))
        assert len(sums) == (36-p if p < 18 else p)


def test_third_port_bridges_the_entire_integer_gap_not_just_some_residues():
    q = 9
    for p in range(4*q+1,6*q+1):
        weights = (*balanced_digit_weights(3),*(3*w for w in balanced_digit_weights(3)),
                   -q,p-2*q,p-4*q)
        sums = {sum(w for bit,w in enumerate(weights) if word >> bit & 1)
                for word in range(1 << len(weights))}
        assert sums == set(range(min(sums),max(sums)+1))
        assert len(sums) == 2*p-4*q


@pytest.mark.parametrize('p,left_q,right_q',[(53,13,17),(67,17,19),(73,13,19),(79,19,23)])
def test_mixed_parent_interfaces_cover_all_values_and_negation_independently(p,left_q,right_q):
    for base in (left_q,right_q):
        basis = balanced_interval_extension(base,1,p)
        offset = negation_offset(basis,p)
        values = (side_residues(basis,p)+offset) % p
        assert set(map(int,values)) == set(range(p))
        assert np.all((values+values[::-1]) % p == 0)


@pytest.mark.parametrize('original,auxiliary',[(4,0),(3,1),(2,2),(3,3)])
def test_zero_fields_follow_the_lifted_cache_layout_and_prove_complement_symmetry(original,auxiliary):
    width = original+auxiliary
    rows = zero_field_equalities(width,original)
    words = np.arange(1 << width,dtype=np.uint64)
    bits = ((words[:,None] >> np.arange(width,dtype=np.uint64)) & 1).astype(np.int8)
    features = lifted_qubo_features(bits,original)
    q = 2*(np.arange(rows.shape[1],dtype=np.int64) % 5-2)
    linear_columns = [int(np.flatnonzero(row == 2)[0]) for row in rows]
    q[linear_columns] = 0
    q[linear_columns] = -(rows @ q)//2
    assert np.all(rows @ q == 0)
    assert np.array_equal(features @ q,(features @ q)[::-1])
    q[linear_columns[-1]] += 1
    assert not np.array_equal(features @ q,(features @ q)[::-1])

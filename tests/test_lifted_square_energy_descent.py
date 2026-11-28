import numpy as np
import pytest

from scripts.search_lifted_square_energy_descent import (
    state_table,inherited_state_energies,adjust_basis,select_minimum_words,restart_alternative,
    significant_quality_improvement,plateau_requires_restart,initial_violation_rows)
from scripts.polish_cached_modular_leaf import lifted_qubo_features


def test_lifted_square_groups_cover_every_state_block_without_changing_semantics():
    bits,matrix,margins,groups = state_table(2,[1],[1],2)
    assert matrix.shape == (16,11)
    q = np.zeros(11,dtype=np.int64)
    q[0],q[1],q[2] = 1,1,-2
    energy = matrix @ q
    assert np.all(energy >= margins)
    assert all(energy[group].min() == 0 for group in groups)
    assert [list(group) for group in groups] == [[0,4,8,12],[3,7,11,15]]


def test_inherited_state_energies_keep_auxiliary_cache_order_on_new_radix_ports():
    # Parent Q=x+y-2xy+a(3x+4y)+5a+6 in cache order.
    source = dict(left_basis=[1],right_basis=[1],auxiliary_bits=1,
                  coefficients=[1,1,-2,3,4,5,6])
    bits,_matrix,_margins,_groups = state_table(3,[1,1],[1,1],1)
    energy = inherited_state_energies(bits,source,2,4)
    x,y,a = bits[:,0],bits[:,2],bits[:,4]
    assert np.array_equal(energy,x+y-2*x*y+a*(3*x+4*y)+5*a+6)


def test_incomplete_interfaces_and_oversized_state_spaces_are_rejected():
    with pytest.raises(ValueError,match='interfaces'):
        state_table(5,[1],[1],1)
    with pytest.raises(ValueError,match='fixed-state'):
        state_table(2,[1],[1],4)


def test_same_width_radix_transfer_preserves_port_count_and_parent():
    parent = [1,1,1,2,6,11,14,4]
    child = adjust_basis(parent,43,replace=6)
    assert child == [1,1,1,2,6,11,14,6] and parent[-1] == 4
    assert len(child) == len(parent)
    assert adjust_basis([1],3,append=1) == [1,1]
    with pytest.raises(ValueError):
        adjust_basis(parent,43,append=2,replace=6)
    with pytest.raises(ValueError):
        adjust_basis(parent,43,replace=43)


def test_square29_parent_three_port_extension_is_a_complete_small_interface():
    left = adjust_basis([1,2,4,4,8,16,4],41,append=1)
    right = adjust_basis([1,3,9,7,15],41,append_digits=[1,5])
    bits,matrix,_margins,groups = state_table(41,left,right,1)
    assert bits.shape == (65536,16) and matrix.shape[1] == 137
    assert len(groups) == 41 and all(len(group) for group in groups)
    with pytest.raises(ValueError):
        adjust_basis([1],41,append_digits=[1,2,3])


def test_fresh_zero_coefficient_states_are_not_accidentally_pinned_to_zero():
    groups = [np.arange(64,dtype=np.int64) for _ in range(32)]
    energy = np.zeros(64)
    a = select_minimum_words(groups,energy,np.random.default_rng(0),4,2)
    b = select_minimum_words(groups,energy,np.random.default_rng(0),4,2)
    assert a == b and {word >> 4 for word in a} == {0,1,2,3}
    # First-argmin remains unchanged for the pure-radix search.
    assert select_minimum_words(groups,energy,np.random.default_rng(0),6,0) == (0,)*32


def test_restart_chooses_state_before_nearest_eight_shortlist():
    rng = np.random.default_rng(0)
    group = np.arange(64,dtype=np.int64)
    energy = np.zeros(64)
    words = [restart_alternative(group,0,energy,rng,4,2) for _ in range(32)]
    assert {word >> 4 for word in words} == {0,1,2,3}
    assert 0 not in words


def test_state_tie_breaking_never_selects_a_higher_energy_block():
    group = np.arange(16,dtype=np.int64)
    energy = np.ones(16)
    energy[7] = 0
    assert select_minimum_words([group],energy,np.random.default_rng(0),3,1) == (7,)


def test_changed_tied_states_still_restart_when_the_actual_objective_is_flat():
    assert not significant_quality_improvement((-62,24-1e-10),(-62,24))
    assert significant_quality_improvement((-63,100),(-62,24))
    assert significant_quality_improvement((-62,23.9),(-62,24))
    assert not plateau_requires_restart((1,2),(3,4),1,4)
    assert plateau_requires_restart((1,2),(3,4),1,5)


def test_byte_features_equal_the_legacy_float_features_exactly():
    bits,_matrix,_margins,_groups = state_table(2,[1],[1],2)
    compact = lifted_qubo_features(bits,2,dtype=np.int8)
    legacy = lifted_qubo_features(bits,2)
    assert compact.dtype == np.int8 and legacy.dtype == np.float64
    assert np.array_equal(compact,legacy)
    assert compact.nbytes*8 == legacy.nbytes


def test_initial_row_warming_uses_only_true_cube_violations_and_honors_the_limit():
    margins = np.array([0,1,1,0,1])
    energy = np.array([0,0,-3,2,1])
    assert set(initial_violation_rows(margins,energy)) == {1,2}
    assert initial_violation_rows(margins,energy,1) == (2,)
    with pytest.raises(ValueError):
        initial_violation_rows(margins,energy,0)

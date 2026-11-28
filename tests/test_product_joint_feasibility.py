import numpy as np
import pytest

from scripts.probe_product_joint_feasibility import (
    negation_representative_groups,real_incumbent_diagnostics,complement_cube_rows)
from scripts.probe_balanced_prime_power_leaves import zero_field_equalities
from scripts.search_lifted_square_energy_descent import state_table
from scripts.probe_balanced_prime_power_leaves import balanced_prime_power_basis


@pytest.mark.parametrize('exponent,auxiliary',[(1,0),(1,1),(2,2)])
def test_negation_reduction_counts_every_unit_pair_and_complements_state_bits(exponent,auxiliary):
    p = 3**exponent
    basis = balanced_prime_power_basis(3,exponent)
    bits,_matrix,_margins,groups = state_table(p,basis,basis,auxiliary,'product',1)
    reduced = negation_representative_groups(p,basis,basis,bits,groups)
    assert len(reduced)*2 == len(groups)
    recovered = {tuple(group) for group in reduced}
    mask = (1 << bits.shape[1])-1
    recovered.update(tuple(np.sort(group ^ mask)) for group in reduced)
    assert recovered == {tuple(np.sort(group)) for group in groups}


def test_negation_reduction_does_not_assume_arbitrary_radices_are_symmetric():
    bits,_matrix,_margins,groups = state_table(3,(1,1),(1,1),0,'product',1)
    with pytest.raises(ValueError,match='zero-sum'):
        negation_representative_groups(3,(1,1),(1,1),bits,groups)


def test_real_diagnostics_keep_numerical_cube_and_fiber_failures_separate():
    matrix = np.eye(3)
    result = real_incumbent_diagnostics(matrix,np.array([0,0,1]),
        [np.array([0]),np.array([1])],np.array([0,0.01,0.9]),[0,1],np.array([[1,0,0]]))
    assert result['violated_cube_rows'] == 1
    assert result['worst_cube_margin_residual'] == pytest.approx(-0.1)
    assert result['max_selected_zero_residual'] == pytest.approx(0.01)
    assert result['approximately_zero_fibers'] == 1
    assert result['field_residual'] == 0


@pytest.mark.parametrize('auxiliary',[0,1,2])
def test_half_cube_inequalities_are_exactly_equivalent_with_enforced_zero_fields(auxiliary):
    basis = balanced_prime_power_basis(3,2)
    bits,matrix,margins,_groups = state_table(9,basis,basis,auxiliary,'product',1)
    rows = complement_cube_rows(margins)
    assert len(rows)*2 == len(margins)
    fields = zero_field_equalities(bits.shape[1],8)
    q = 2*(np.arange(matrix.shape[1],dtype=np.int64) % 7-3)
    linear = [int(np.flatnonzero(row == 2)[0]) for row in fields]
    q[linear] = 0
    q[linear] = -(fields @ q)//2
    energy = matrix @ q
    assert np.array_equal(energy,energy[::-1])
    assert np.min(energy-margins) == np.min((energy-margins)[rows])


def test_cube_reduction_rejects_asymmetric_or_non_cube_tables():
    with pytest.raises(ValueError):
        complement_cube_rows([0,0,1,0])
    with pytest.raises(ValueError):
        complement_cube_rows([0,1,0])

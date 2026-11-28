import pytest

from compiler.odd_prime_cube import construct, verify
from compiler.prime_square_cube_lift import affine_relabel_obstruction, construct as cross_digit_construct
from sat_qubo.shared_crt import carry_save_shared_crt_factoring_bqm, carry_save_shared_crt_witness
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, metrics, residues, scaled_target
from scripts.admit_anchored_prime_squares import component_cube_audit
from scripts.admit_odd_prime_cubes import audit_from_local_truth_tables


@pytest.mark.parametrize("prime,variables,cap", [(3, 6, 3), (5, 21, 3), (7, 36, 7)])
def test_prime_cubes_match_local_atoms_and_exhaustive_unit_inverse_targets(prime, variables, cap):
    leaf = construct(prime)
    a = verify(leaf)
    other = audit_from_local_truth_tables(leaf)
    assert leaf["variables"] == variables and leaf["auxiliary_bits"] == 0
    assert metrics(leaf)["maxQ"] == cap
    assert a["unit_pairs"] == other["witnesses_by_left_residue"] == prime**3-prime**2
    doubled = scaled_target(leaf, 2)
    for word in a["all_zero_words"]:
        bits = tuple((word >> i) & 1 for i in range(variables))
        x, y = residues(doubled, bits)
        assert x*y % prime**3 == 2


def test_prime_cube_typing_rejects_changed_gauge_or_energy():
    leaf = construct(7)
    with pytest.raises(ValueError, match="left_offset"):
        verify(dict(leaf, left_offset=(leaf["left_offset"]+1) % 343))
    with pytest.raises(ValueError, match="coefficients"):
        verify(dict(leaf, coefficients=(*leaf["coefficients"][:-1], 1)))


@pytest.mark.parametrize("m,left,right,cap,method", [
    (125,7,11,3,"integer_truncated_prime_cube_inverse"),
    (343,11,13,3,"integer_cross_digit_corrected_prime_cube"),
])
def test_published_prime_cube_binds_binary_factor_range(m, left, right, cap, method):
    selected = compile_shared_inverse_leaf(m, coefficient_cap=cap)
    assert selected["verification"]["proof_method"] == method
    bqm, metadata = carry_save_shared_crt_factoring_bqm(
        left*right, left.bit_length(), right.bit_length(), (m,), binding="hybrid-carry",
    )
    witness = carry_save_shared_crt_witness(metadata, left, right)
    assert set(witness) == set(bqm.variables)
    assert bqm.energy(witness) == 0


def test_cross_digit_cube_audits_entire_native_assignment_space():
    parent = compile_shared_inverse_leaf(49)
    leaf = cross_digit_construct(parent)
    assert leaf["variables"]==30 and not leaf["auxiliary_bits"] and metrics(leaf)["maxQ"]==3
    proof = verify(leaf)
    assert proof["unit_pairs"]==294
    a = component_cube_audit(leaf["coefficients"],30,parent["variables"])
    assert a["assignments"]==1<<30
    assert a["all_zero_words"]==proof["all_zero_words"] and a["minimum_invalid_energy"]==1
    for code in a["all_zero_words"]:
        x,y = residues(scaled_target(leaf,2),[(code>>i)&1 for i in range(30)])
        assert x*y%343==2
    with pytest.raises(ValueError,match="right_offset"):
        verify(dict(leaf,right_offset=(leaf["right_offset"]+1)%343))


def test_cross_digit_rectangle_proves_missing_affine_correction():
    parent = compile_shared_inverse_leaf(49)
    first = affine_relabel_obstruction(parent,7,1,48,384)
    assert first["target_modulus"]==343 and first["mixed_product_residue"]==294
    cube = compile_shared_inverse_leaf(343)
    onward = affine_relabel_obstruction(cube,7,1,48,12582912)
    assert onward["target_modulus"]==2401 and onward["mixed_product_residue"]==1029
    with pytest.raises(ValueError,match="disjoint"):
        affine_relabel_obstruction(parent,7,1,48,48)

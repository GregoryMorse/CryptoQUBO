import pytest

from compiler.odd_prime_affine_elimination import audit_substitution, construct, verify
from compiler.odd_prime_fourth import audit_local_tables, construct_fifth
from sat_qubo.shared_inverse_leaf import metrics, verify_shared_leaf_certificate
from sat_qubo.modular_cache import _zero_auxiliary_terms


def test_fifth_completion_uses_completed_square_and_covers_every_unit():
    leaf = construct_fifth("direct")
    assert leaf["variables"] == 58 and leaf["auxiliary_bits"] == 0
    proof = verify_shared_leaf_certificate(leaf)
    assert proof["unit_pairs"] == audit_local_tables(leaf)["inverse_indexed_witnesses"] == 2500


@pytest.mark.parametrize("power,recipe,width,aux,cap,pairs", [
    (4, "low-carry", 38, 0, 9, 500),
    (4, "direct", 37, 1, 40, 500),
    (5, "low-carry", 58, 0, 10, 2500),
])
def test_integer_projection_matches_literal_atoms_including_nonboolean_lifts(
        power, recipe, width, aux, cap, pairs):
    leaf = construct(power, recipe)
    assert leaf["variables"] == width and leaf["auxiliary_bits"] == aux
    assert metrics(leaf)["maxQ"] == cap
    assert verify(leaf)["unit_pairs"] == pairs
    exact = audit_substitution(leaf)
    assert exact["coefficient_basis_rows"] == 1+width+width*(width-1)//2
    assert all(c["valid_pairs"] == 25 for c in exact["reduced_cells"])


def test_audit_does_not_accept_changed_affine_offset_or_multilinear_squares():
    leaf = construct(4, "low-carry")
    with pytest.raises(ValueError, match="offset"):
        audit_substitution(dict(leaf, left_offset=leaf["left_offset"]+1))
    altered = (*leaf["coefficients"][:-1], leaf["coefficients"][-1] + 1)
    with pytest.raises(ValueError, match="pullback"):
        audit_substitution(dict(leaf, coefficients=altered))


def test_625_complement_reaches_its_coupling_floor_and_transports_all_zeros():
    old = construct(4, "low-carry")
    mask = 7808
    new = construct(4, "low-carry", complement_word=mask)
    before, after = verify(old), verify(new)
    assert sorted(w ^ mask for w in before["all_zero_words"]) == after["all_zero_words"]
    assert before["unit_pairs"] == after["unit_pairs"] == 500
    _, _, couplers = _zero_auxiliary_terms(old["coefficients"], old["variables"])
    assert metrics(new)["maxQ"] == max(map(abs, couplers.values())) == 8
    assert metrics(new)["maxh"] == metrics(old)["maxh"]
    assert audit_substitution(new)["off_domain_boolean_guards_checked"]

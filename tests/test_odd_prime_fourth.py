import pytest

from compiler.odd_prime_fourth import (
    audit_local_tables, audit_mixed_cell, construct, verify,
)
from compiler.odd_prime_affine_elimination import projected_left_decoder
from compiler.odd_prime_fourth import projected_left_decoder as projected_fourth_decoder
from compiler.prime_seven_fourth import construct as construct_seven
from sat_qubo.shared_crt import carry_save_shared_crt_factoring_bqm, carry_save_shared_crt_witness
from sat_qubo.shared_inverse_leaf import (
    compile_shared_inverse_leaf, metrics, residues, scaled_target, verify_shared_leaf_certificate,
)


@pytest.mark.parametrize("p,layout,width,cap", [(3, "direct", 12, 12),
                                               (5, "direct", 38, 40), (5, "carry", 39, 9)])
def test_fourth_inverse_exact_and_the_entire_correction_cell(p, layout, width, cap):
    leaf = construct(p, layout)
    proof = verify(leaf)
    assert leaf["variables"] == width and leaf["auxiliary_bits"] == 0
    assert metrics(leaf)["maxQ"] == cap
    assert proof["unit_pairs"] == audit_local_tables(leaf)["inverse_indexed_witnesses"] == p**4-p**3
    assert audit_mixed_cell(leaf)["zero_assignments"] == p*p
    other = scaled_target(leaf, 2)
    for word in proof["all_zero_words"]:
        x, y = residues(other, tuple(word >> i & 1 for i in range(width)))
        assert x*y % p**4 == 2


@pytest.mark.parametrize("field", ["left_offset", "right_offset", "coefficients"])
def test_fourth_typed_proof_rejects_tampering(field):
    leaf = construct(5, "carry")
    value = leaf[field]
    leaf[field] = (*value[:-1], value[-1]+1) if isinstance(value, tuple) else value+1
    with pytest.raises(ValueError, match=field):
        verify(leaf)


@pytest.mark.parametrize("cap", [64, 16])
def test_live_mod625_selector_and_complete_binary_to_residue_binding(cap):
    leaf = compile_shared_inverse_leaf(625, coefficient_cap=cap)
    width = leaf["variables"]
    assert width == 38
    assert leaf["odd_prime_affine_elimination"]["recipe"] == "low-carry"
    assert metrics(leaf)["maxQ"] == 8
    assert leaf["verification"]["unit_pairs"] == 500
    offset, weights = projected_left_decoder(leaf)
    assert sum(bool(w) for w in weights) < sum(bool(w) for w in leaf["left_weights"])
    for word in leaf["verification"]["all_zero_words"]:
        bits = tuple(word >> i & 1 for i in range(width))
        assert (offset+sum(w*b for w, b in zip(weights, bits))) % 625 == residues(leaf, bits)[0]
    # The single leaf covers the exact odd 4x5 factor box.
    bqm, metadata = carry_save_shared_crt_factoring_bqm(
        13*17, 4, 5, (625,), coefficient_cap=cap, binding="hybrid-carry",
        project_decoder_relations=True)
    state = carry_save_shared_crt_witness(metadata, 13, 17)
    assert set(state) == set(bqm.variables)
    assert bqm.energy(state) == 0


@pytest.mark.parametrize("version,width,cap",[(4,50,56),(5,49,112),(7,49,70),
                                            (9,49,64),(11,48,175),(12,48,44)])
def test_seven_fourth_affine_pullback_full_cube(version,width,cap):
    leaf = construct_seven(version)
    assert (leaf["variables"],leaf["auxiliary_bits"],metrics(leaf)["maxQ"]) == (width,0,cap)
    proof = verify_shared_leaf_certificate(leaf)
    assert proof["assignments"] == 1<<width
    assert proof["minimum_invalid_energy"] == 1
    assert proof["unit_pairs"] == 2058
    assert len(proof["all_zero_words"]) == 2352
    leaf["verification"] = proof
    offset,weights = projected_fourth_decoder(leaf)
    fresh = scaled_target(leaf,2)
    for word in proof["all_zero_words"]:
        bits = tuple(word>>i&1 for i in range(width))
        x,y = residues(fresh,bits)
        assert (offset+sum(w*b for w,b in zip(weights,bits)))%2401 == x
        assert x*y%2401 == 2
    with pytest.raises(ValueError,match="right_offset"):
        verify_shared_leaf_certificate(dict(leaf,right_offset=(leaf["right_offset"]+1)%2401))


def test_live_mod2401_projects_and_binds_complete_factor_box():
    leaf = compile_shared_inverse_leaf(2401,coefficient_cap=64)
    assert leaf["variables"] <= 48 and leaf["auxiliary_bits"] == 0
    assert leaf["verification"]["unit_pairs"] == 2058
    bqm,meta = carry_save_shared_crt_factoring_bqm(
        13*17,4,5,(2401,),coefficient_cap=64,binding="hybrid-carry",
        project_decoder_relations=True)
    witness = carry_save_shared_crt_witness(meta,13,17)
    assert set(witness) == set(bqm.variables) and bqm.energy(witness) == 0

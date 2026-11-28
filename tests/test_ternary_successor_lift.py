import pytest

from compiler.ternary_successor_lift import construct, projected_left_decoder, verify
from sat_qubo.modular_cache import _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import (
    compile_shared_inverse_variant, metrics, residues, scaled_target, shared_inverse_portfolio,
)


def test_first_successor_via_affine_ternary_correction():
    leaf = construct(dict(modulus=3,target=1,variables=1,auxiliary_bits=0,
                          left_offset=1,right_offset=1,left_weights=(1,),right_weights=(1,),
                          coefficients=_zero_auxiliary_vector(0,(0,),{})),(0,1),())
    proof = verify(leaf)
    assert proof["unit_pairs"] == 6
    assert len(proof["all_zero_words"]) == 8


@pytest.mark.parametrize("version,cap,expected", [(2,64,43),(3,16,44),(1,9,48)])
def test_mod2187_retained_successor_variants_and_target_scaling(version,cap,expected):
    portfolio = shared_inverse_portfolio(include_adapter_variants=True)[2187]
    source = next(e for e in portfolio.values()
                  if e.get("ternary_successor",{}).get("version")==version)
    leaf = compile_shared_inverse_variant(source,coefficient_cap=cap)
    assert leaf["variables"] == expected and leaf["auxiliary_bits"] == 0
    assert metrics(leaf)["maxQ"] <= cap
    proof = leaf["verification"]
    assert proof["unit_pairs"] == 1458
    assert proof["explicit_parent_assignments"] == 1<<21
    assert proof["covered_cube_assignments"] == 1<<leaf["variables"]
    fresh = scaled_target(leaf,2)
    off,weights = projected_left_decoder(fresh)
    for word in proof["all_zero_words"]:
        bits = tuple(word>>j&1 for j in range(leaf["variables"]))
        x,y = residues(fresh,bits)
        assert x*y%2187 == 2
        assert (off+sum(w*b for w,b in zip(weights,bits)))%2187 == x
    with pytest.raises(ValueError,match="right_offset"):
        verify(dict(leaf,right_offset=(leaf["right_offset"]+1)%2187))

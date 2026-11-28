import pytest

from compiler.ternary_collective_pullback import construct, verify
from compiler.ternary_successor_lift import construct as collective
from sat_qubo.shared_inverse_leaf import metrics, residues, scaled_target, shared_inverse_portfolio


@pytest.mark.parametrize("version,cap,expected",[(2,64,42),(3,16,43)])
def test_ternary_pullback_recovers_complete_inverse_graph(version,cap,expected):
    portfolio = shared_inverse_portfolio(include_adapter_variants=True)[2187]
    old = next(e for e in portfolio.values()
               if e.get("ternary_successor",{}).get("version")==version)
    spec = old["ternary_successor"]
    base = collective(spec["parent"],spec["linear"],spec["terms"],
                      version=spec["version"],order_strength=spec.get("order_strength",9))
    leaf = construct(base)
    assert (leaf["variables"],leaf["auxiliary_bits"]) == (expected,0)
    assert metrics(leaf)["maxQ"] <= cap
    proof = verify(leaf)
    assert proof["unit_pairs"] == 1458
    assert proof["covered_cube_assignments"] == 1<<expected
    assert len(proof["all_zero_words"]) == 3656
    assert len(proof["exposed_by_antisymmetric_shift"]) == (3 if cap==64 else 4)
    target2 = scaled_target(leaf,2)
    for w in proof["all_zero_words"]:
        x,y = residues(target2,tuple(w>>i&1 for i in range(expected)))
        assert x*y%2187 == 2
    with pytest.raises(ValueError,match="left_offset"):
        verify(dict(leaf,left_offset=(leaf["left_offset"]+1)%2187))

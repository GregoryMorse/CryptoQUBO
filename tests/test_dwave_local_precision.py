import dimod
import pytest

from scripts.audit_dwave_local_precision import local_audit, readout_decoder


def test_counts_physical_couplers_including_multiple_edges_per_logical_coupling():
    logical = dimod.BinaryQuadraticModel({"a": -1, "b": -1}, {("a", "b"): -.5}, 0, "SPIN")
    physical = dimod.BinaryQuadraticModel({0: -.5, 1: -.5, 2: -1},
                                         {(0, 1): -2, (0, 2): -.25, (1, 2): -.25}, 0, "SPIN")
    rows = local_audit(logical, physical, {"a": [0, 1], "b": [2]}, {"a": 1, "b": 1}, 2)

    for mode, (h, j, radius) in {
        "one_logical_flip": (2, 2, 3/16),
        "two_logical_flips": (3, 0, 4/12),
        "proper_chain_cut": (1, 2, 5.5/12),
    }.items():
        row = rows[mode]["worst"]
        assert (row["field_terms"], row["coupler_terms"]) == (h, j)
        assert row["tie_radius"] == pytest.approx(radius)
        members = {"a": [0, 1], "b": [2]}
        move = (set(row["move"]) if mode == "proper_chain_cut" else
                {q for v in row["move"] for q in members[v]})
        modified = physical.copy()
        modified.scale(.5)
        for q in move:
            modified.add_linear(q, radius)
        for q, r in physical.quadratic:
            if (q in move) != (r in move):
                modified.add_quadratic(q, r, radius)
        assert modified.energy({q: 1 for q in physical.variables}) == pytest.approx(
            modified.energy({q: -1 if q in move else 1 for q in physical.variables})
        )


def test_readout_filter_ignores_non_readout_moves_and_handles_complements():
    # The first factor's middle bit is the complement of its exported port.
    decode = readout_decoder((5, 3), {"readout": 1, "replica": 1},
                              ((0, "readout", 0), (0, 0)), complemented=True)
    assert decode(("replica",)) == [5, 3]
    assert decode(("readout",)) == [7, 3]
    logical = dimod.BinaryQuadraticModel({"readout": -2, "replica": -1}, {}, 0, "SPIN")
    physical = dimod.BinaryQuadraticModel({0: -2, 1: -1}, {}, 0, "SPIN")
    rows = local_audit(logical, physical, {"readout": [0], "replica": [1]},
                       {"readout": 1, "replica": 1}, 2, factor_product=decode, factors=(5, 3))
    singles = rows["one_logical_flip"]
    assert singles["worst"]["move"] == ["replica"]
    assert singles["invalid_factor_readout"]["checked"] == 1
    assert singles["invalid_factor_readout"]["worst"]["decoded_factors"] == [7, 3]

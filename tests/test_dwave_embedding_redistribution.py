"""Exact controls for redistributing a fixed physical placement."""

from dataclasses import replace
from fractions import Fraction
from itertools import product

import pytest

dimod = pytest.importorskip("dimod")
pytest.importorskip("dwave.system")
pytest.importorskip("minorminer")
import networkx as nx

from scripts.analyze_dwave_single_leaf_factoring import _ideal_graph, embedded_ising_scale
from scripts.redistribute_dwave_embedding import redistribute, round_partition, verify_aligned


def test_round_partition_preserves_nonintegral_signed_totals():
    for bias in (-3.75, 0.25):
        parts = round_partition([0.2, 0.7, 1.49], bias)
        assert sum(map(Fraction, parts)) == Fraction(bias)
        assert all(p * bias >= 0 and (Fraction(p)*4096).denominator == 1 for p in parts)


@pytest.mark.parametrize("reserve", (1, 3))
def test_all_spin_assignments_and_retained_coupling_budget(reserve):
    graph = nx.complete_graph(3)
    emb = {"a": [0, 1], "b": [2]}
    _, profile = _ideal_graph()
    profile = replace(profile, per_group_coupling_range=None, per_qubit_coupling_range=(-4, 4))
    logical = dimod.BinaryQuadraticModel({"a": 1, "b": 0.25}, {("a", "b"): 4}, 2, dimod.SPIN)
    unit = dimod.BinaryQuadraticModel({0: 1, 1: 0, 2: 0.25}, {(0, 1): -1, (0, 2): 4}, 3, dimod.SPIN)
    optimized, certificate = redistribute(logical, emb, graph, profile, unit, repair_margin=reserve)
    verify_aligned(logical, optimized, emb, graph)
    divisor = embedded_ising_scale(optimized, graph, profile)["autoscale_divisor"]
    assert 2 <= divisor < 2.51
    assert certificate["checked_cuts"] == 1
    assert Fraction(certificate["repair_margin"]) >= reserve
    for a, b, c in product((-1, 1), repeat=3):
        energy = optimized.energy({0: a, 1: b, 2: c})
        if a == b:
            assert energy == logical.energy({"a": a, "b": c})
        else:
            assert energy >= min(logical.energy({"a": s, "b": c}) for s in (-1, 1)) + reserve
    optimized.linear[0] += 1
    with pytest.raises(ValueError, match="altered"):
        verify_aligned(logical, optimized, emb, graph)

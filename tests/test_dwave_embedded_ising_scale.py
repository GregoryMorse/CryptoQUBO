"""Offline checks for signed and aggregate Ising hardware scaling."""

from dataclasses import replace

import pytest

dimod = pytest.importorskip("dimod")
pytest.importorskip("dwave.system")
pytest.importorskip("minorminer")

from dwave.system.coupling_groups import coupling_groups

from scripts.analyze_dwave_single_leaf_factoring import (
  _ideal_graph,
  best_coupler_sign_gauge,
  embedded_ising_scale,
)


@pytest.mark.parametrize("bias, expected", [(6, 6), (-6, 3), (0.25, 0.25)])
def test_signed_coupler_limits(bias, expected):
  graph, profile = _ideal_graph()
  u, v = next(iter(graph.edges))
  bqm = dimod.BinaryQuadraticModel({}, {(u, v): bias}, 0, dimod.SPIN)
  result = embedded_ising_scale(bqm, graph, profile)
  assert result["autoscale_divisor"] == expected
  assert result["required_hardware_downscale"] == max(1, expected)


def test_signed_coupling_group_can_dominate():
  graph, profile = _ideal_graph()
  group = next(group for group in coupling_groups(graph) if len(group) >= 8)
  bqm = dimod.BinaryQuadraticModel({}, dict.fromkeys(group, -2), 0, dimod.SPIN)
  result = embedded_ising_scale(bqm, graph, profile)
  assert result["autoscale_divisor"] == pytest.approx(2 * len(group) / 13)
  assert result["autoscale_limiting_term"] == "coupling_groups"


def test_legacy_qubit_totals_and_fields():
  graph, profile = _ideal_graph()
  profile = replace(profile, per_group_coupling_range=None,
                    per_qubit_coupling_range=(-4, 2))
  v = max(graph, key=graph.degree)
  edges = [(v, w) for w in list(graph.neighbors(v))[:3]]
  bqm = dimod.BinaryQuadraticModel({v: -9}, dict.fromkeys(edges, 2), 0, dimod.SPIN)
  result = embedded_ising_scale(bqm, graph, profile)
  assert result["autoscale_factors"] == {"fields": 1.5, "couplers": 2, "qubit_totals": 3}


def test_chain_preserving_gauge_matches_brute_force():
  from itertools import product

  _, profile = _ideal_graph()
  embedding = {"a": [0, 1], "b": [2], "c": [3]}
  bqm = dimod.BinaryQuadraticModel(
    {0: -4}, {(0, 1): -6, (0, 2): 8, (1, 3): 6, (2, 3): 5}, 0, dimod.SPIN,
  )

  def score(model):
    return max(max(j, -j / 2) for j in model.quadratic.values())

  transformed, flipped, optimum = best_coupler_sign_gauge(bqm, embedding, profile)
  exhaustive = []
  for bits in product((False, True), repeat=len(embedding)):
    candidate = bqm.copy()
    for bit, chain in zip(bits, embedding.values()):
      if bit:
        for q in chain:
          candidate.flip_variable(q)
    exhaustive.append(score(candidate))
  assert optimum == score(transformed) == min(exhaustive) == 5
  assert transformed.get_quadratic(0, 1) == -6
  state = dict.fromkeys(range(4), 1)
  flipped_qubits = {q for v in flipped for q in embedding[v]}
  assert transformed.energy({q: -1 if q in flipped_qubits else 1 for q in state}) == bqm.energy(state)

"""Exact finite controls for witness-free chain repair."""

from dataclasses import replace
from fractions import Fraction
from itertools import product

import pytest

dimod = pytest.importorskip("dimod")
pytest.importorskip("dwave.system")
pytest.importorskip("minorminer")
import networkx as nx

from scripts.analyze_dwave_single_leaf_factoring import _ideal_graph
from scripts.benchmark_dwave_matched_margins import certified_result
from scripts.optimize_dwave_chain_preflight import (
  cut_obligations,
  joint_external_bound,
  minimum_repair_bound,
  optimize_chain_weights,
  with_chain_weights,
)


def test_all_external_spins_and_aligned_energies():
  chains = {"a": [0, 1, 2], "b": [3], "c": [4]}
  h = {0: 1, 1: -2, 2: 1.5, 3: -0.5, 4: 0}
  j = {(0, 1): -1, (1, 2): -1, (0, 3): 3, (1, 3): -3, (2, 4): 1}
  unit = dimod.BinaryQuadraticModel(h, j, 0, dimod.SPIN)
  internal, _, cuts = cut_obligations(unit, chains)
  assert len(cuts) == 3
  certified = with_chain_weights(unit, internal, [4.5, 6])
  assert minimum_repair_bound(cuts, [4.5, 6]) >= Fraction(1)
  for bits in product((-1, 1), repeat=len(h)):
    state = dict(enumerate(bits))
    if len(set(bits[:3])) == 1:
      assert certified.energy(state) == unit.energy(state)
    else:
      fixed = (certified.energy({**state, **dict.fromkeys(range(3), sign)})
               for sign in (-1, 1))
      assert min(fixed) <= certified.energy(state) - 1


def test_per_edge_optimization_with_aggregate_limit():
  chains = {"a": [0, 1, 2]}
  graph = nx.path_graph(3)
  unit = dimod.BinaryQuadraticModel(
    {0: 6, 1: -10, 2: 2}, {(0, 1): -1, (1, 2): -1}, 0, dimod.SPIN,
  )
  _, base = _ideal_graph()
  profile = replace(base, h_range=(-24, 24), extended_j_range=(-10, 10),
                    per_group_coupling_range=None, per_qubit_coupling_range=(-6, 8))
  result = optimize_chain_weights(unit, chains, graph, profile)
  assert result["certified_uniform"]["autoscale_divisor"] == pytest.approx(13 / 6)
  assert result["lp_divisor_before_rounding"] == pytest.approx(1.5)
  optimum = result["certified_per_edge"]
  assert optimum["autoscale_divisor"] == pytest.approx(1.5, abs=0.0002)
  assert optimum["autoscale_limiting_term"] == "qubit_totals"
  assert optimum["guaranteed_raw_repair_margin"] >= 1


def test_joint_repair_bound_cancels_shared_load_and_handles_fractional_roots():
  assert joint_external_bound({0: 4}, {0: 4}) == 0
  # At lambda = 2/5, the shared large interaction cancels. The
  # independent interaction on the right then has bound 3/5.
  assert joint_external_bound({0: 6}, {0: 4, 1: 1}) == Fraction(3, 5)


def test_matched_benchmark_scores_normalized_energy_not_raw_bias():
  graph = nx.path_graph(2)
  _, profile = _ideal_graph()
  profile = replace(profile, per_group_coupling_range=None)
  spin = dimod.BinaryQuadraticModel({"a": -0.5}, {}, 0.5, dimod.SPIN)
  row = certified_result(spin, {"a": [0, 1]}, graph, profile)
  assert row["chain_cuts"] == 1
  assert row["guaranteed_raw_repair_margin"] >= 1
  assert row["autoscale_divisor"] == pytest.approx(0.25)
  assert row["normalized_certified_gap_floor"] == pytest.approx(4.0)

import json
from pathlib import Path

from scripts.canonicalize_maxq2_fiber_graph import (
  FiberProblem,
  build_feature_fiber_graph,
  degree_two_features,
  exhaustive_verify,
  find_exact_equivalence,
  paired_unit_scale,
  permute_coordinates,
  swap_sides,
  transport_coefficients,
  wl_prefilter_hash,
)


ROOT = Path(__file__).resolve().parents[1]
MAXQ2 = ROOT / "sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json"


def positive(modulus: int):
  payload = json.loads(MAXQ2.read_text(encoding="utf-8"))
  record = next(
    record for record in payload["entries"]
    if int(record["modulus"]) == modulus
  )
  return (
    FiberProblem(
      modulus,
      tuple(record["left_basis"]),
      tuple(record["right_basis"]),
      int(record["target"]),
    ),
    tuple(record["coefficients"]),
  )


def test_graph_encodes_every_row_feature_and_inverse_fiber():
  problem = FiberProblem(5, (1, 1, 3), (1, 1, 3))
  graph = build_feature_fiber_graph(problem)
  features = degree_two_features(problem.n)
  assert sum(data["color"].startswith("row_") for _, data in graph.nodes(data=True)) == 64
  assert sum(data["color"].startswith("feature_") for _, data in graph.nodes(data=True)) == len(features)
  assert sum(data["color"] == "boolean_coordinate" for _, data in graph.nodes(data=True)) == problem.n
  assert sum(data["color"] == "semantic_fiber" for _, data in graph.nodes(data=True)) == 4
  valid_rows = [node for node, data in graph.nodes(data=True) if data["color"] == "row_valid"]
  assert valid_rows
  assert all(
    sum(graph.nodes[neighbor]["color"] == "semantic_fiber" for neighbor in graph[node]) == 1
    for node in valid_rows
  )


def assert_safe_transform(problem, coefficients, transformed):
  source = build_feature_fiber_graph(problem)
  target = build_feature_fiber_graph(transformed)
  # WL is checked only as the necessary prefilter, never as the proof.
  assert wl_prefilter_hash(source) == wl_prefilter_hash(target)
  equivalence = find_exact_equivalence(source, target)
  assert equivalence is not None
  transported = transport_coefficients(coefficients, problem.n, equivalence)
  assert max(map(abs, transported)) <= 2
  assert exhaustive_verify(transformed, transported) == (True, "verified")


def test_coordinate_permutation_is_exact_and_transports_maxq2_certificate():
  problem, coefficients = positive(11)
  assert_safe_transform(problem, coefficients, permute_coordinates(problem))


def test_side_swap_is_exact_and_transports_maxq2_certificate():
  problem, coefficients = positive(13)
  assert_safe_transform(problem, coefficients, swap_sides(problem))


def test_paired_unit_scaling_is_exact_and_transports_maxq2_certificate():
  problem, coefficients = positive(17)
  assert_safe_transform(problem, coefficients, paired_unit_scale(problem))


def test_different_fiber_systems_are_not_declared_equal_by_wl_alone():
  first = build_feature_fiber_graph(FiberProblem(11, (1, 1, 3, 6), (1, 1, 3, 6)))
  second = build_feature_fiber_graph(FiberProblem(13, (1, 2, 4, 6), (1, 2, 4, 6)))
  # The public equality operation performs exact isomorphism even when a WL
  # collision were to occur; this pair is structurally distinct in either case.
  assert find_exact_equivalence(first, second) is None

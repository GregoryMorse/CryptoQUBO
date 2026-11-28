from scripts.generate_modular_feasibility_tree import (
  normalize_tree,
  summary,
  supplement_with_known_certificates,
)


def _node(identity, modulus, left, right, coefficients, parent=None):
  return {
    "id": identity, "parent": parent, "depth": 0 if parent is None else 1,
    "modulus": modulus, "target": 1, "left_basis": left,
    "right_basis": right, "auxiliary_bits": 0,
    "selected_rows": [], "coefficients": coefficients,
  }


def test_master_retains_all_nodes_not_only_best():
  source = {
    "format": "cryptoqubo.append-gap-leaf-tree.v1", "status": "complete",
    "scope": {"append_policy": "gap"},
    "nodes": [
      _node("a", 2, [1], [1], [2]),
      _node("b", 3, [1, 1], [1, 1], [2], "a"),
      _node("c", 3, [1, 2], [1, 1], [4], "a"),
    ],
    "edges": [
      {"parent": "a", "child": "b", "status": "sat"},
      {"parent": "a", "child": "c", "status": "sat"},
    ],
  }
  payload = normalize_tree(source, "fixture.json")
  assert payload["node_count"] == 3
  assert payload["moduli"][1]["chart_count"] == 2
  assert payload["moduli"][1]["best_node"] == "b"
  assert "n=3 observed-charts=2" in summary(payload)
  assert not payload["scope"]["chart_counts_are_population_censuses"]
  assert payload["scope"]["all_nodes_linked_to_root"]
  assert {node["lineage_status"] for node in payload["nodes"]} == {
    "root", "linked-generated",
  }


def test_unknown_edges_make_scope_explicit():
  source = {
    "format": "cryptoqubo.append-gap-leaf-tree.v1", "status": "complete",
    "nodes": [_node("a", 2, [1], [1], [2])],
    "edges": [{"parent": "a", "status": "no_certificate_within_bounds"}],
  }
  payload = normalize_tree(source, "fixture.json")
  assert payload["scope"]["unresolved_edge_count"] == 1


def test_known_supplement_exposes_mixed_n19_maxq2_leaves():
  source = {
    "format": "cryptoqubo.append-gap-leaf-tree.v1",
    "status": "partial",
    "nodes": [_node("a", 2, [1], [1], [2])],
    "edges": [],
  }
  augmented = supplement_with_known_certificates(source, 19)
  payload = normalize_tree(
    augmented, "fixture.json", maximum_q=2,
  )
  n19 = [node for node in payload["nodes"] if node["modulus"] == 19]
  assert n19
  assert all(node["left_basis"] != node["right_basis"] for node in n19)
  assert min(node["max_abs_coefficient"] for node in n19) == 2
  assert all(
    node["lineage_status"] == "unlinked-verified-certificate"
    for node in n19
  )
  assert not payload["scope"]["all_nodes_linked_to_root"]

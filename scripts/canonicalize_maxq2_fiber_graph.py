#!/usr/bin/env python3
"""Exact graph equivalence for zero-auxiliary bounded modular leaves.

The graph constructed here is the colored incidence graph of the complete
degree-two Boolean feature matrix together with the existential semantic-fiber
partition.  Equality is decided only by a color-preserving NetworkX graph
isomorphism.  The Weisfeiler-Lehman hash is merely a necessary prefilter: this
module deliberately does not claim to compute a canonical label.

No affine, Sidon, collision, distance, or other proxy is used for pruning.
"""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import dataclass
import hashlib
import itertools
import json
import math
from pathlib import Path
import time
from typing import Iterable, Mapping, Sequence

import networkx as nx


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MAXQ2_CACHE = ROOT / "sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json"
DEFAULT_P23 = (
  ROOT / "research_results/fixed_modular_qubo/"
  "basis_catalog_p23_sum_p_bound2_20260805.jsonl"
)
DEFAULT_OUTPUT_DIR = ROOT / "research_results/maxq2_tournament/graph_lane"

Feature = tuple[int, ...]


@dataclass(frozen=True)
class FiberProblem:
  modulus: int
  left_basis: tuple[int, ...]
  right_basis: tuple[int, ...]
  target: int = 1

  def __post_init__(self) -> None:
    if self.modulus < 2:
      raise ValueError("modulus must be at least two")
    if not self.left_basis or not self.right_basis:
      raise ValueError("both bases must be nonempty")
    if any(weight <= 0 for weight in self.left_basis + self.right_basis):
      raise ValueError("basis weights must be positive")
    if math.gcd(self.target, self.modulus) != 1:
      raise ValueError("the target must be a unit")

  @property
  def n(self) -> int:
    return len(self.left_basis) + len(self.right_basis)


@dataclass(frozen=True)
class ExactEquivalence:
  """A proved row/feature/fiber permutation between two incidence graphs."""

  node_mapping: Mapping[tuple, tuple]
  feature_mapping: Mapping[Feature, Feature]
  row_mapping: Mapping[int, int]
  fiber_mapping: Mapping[int, int]


def degree_two_features(variable_count: int) -> tuple[Feature, ...]:
  """Return features in CryptoQUBO coefficient order."""
  return (
    *((index,) for index in range(variable_count)),
    *((first, second)
      for first in range(variable_count)
      for second in range(first + 1, variable_count)),
    (),
  )


def unpack_row(packed: int, variable_count: int) -> tuple[int, ...]:
  return tuple(
    (packed >> (variable_count - 1 - index)) & 1
    for index in range(variable_count)
  )


def _subset_residue(bits: Sequence[int], basis: Sequence[int], modulus: int) -> int:
  return sum(bit * weight for bit, weight in zip(bits, basis)) % modulus


def build_feature_fiber_graph(problem: FiberProblem) -> nx.Graph:
  """Build the exact colored incidence graph of the bounded feasibility MIP.

  Feature vertices are colored by degree.  This is slightly finer than the
  coarsest uniform-bound formulation, but it makes every accepted equivalence
  degree preserving and remains exact for max-|Q|, support, and L1 objectives.
  """
  graph = nx.Graph()
  features = degree_two_features(problem.n)
  for index in range(problem.n):
    graph.add_node(("coordinate", index), color="boolean_coordinate")
  for feature in features:
    color = {
      0: "feature_constant",
      1: "feature_linear",
      2: "feature_quadratic",
    }[len(feature)]
    graph.add_node(("feature", feature), color=color)
    # These incidences root the Boolean monomial basis and force exact graph
    # matches to use one common coordinate permutation for linear and quadratic
    # columns.  Besides being interpretable, this avoids a very symmetric
    # arbitrary-feature-column isomorphism search.
    for index in feature:
      graph.add_edge(("coordinate", index), ("feature", feature))

  units = tuple(
    residue for residue in range(problem.modulus)
    if math.gcd(residue, problem.modulus) == 1
  )
  for residue in units:
    graph.add_node(("fiber", residue), color="semantic_fiber")

  split = len(problem.left_basis)
  for packed in range(1 << problem.n):
    bits = unpack_row(packed, problem.n)
    left = _subset_residue(bits[:split], problem.left_basis, problem.modulus)
    right = _subset_residue(bits[split:], problem.right_basis, problem.modulus)
    valid = left * right % problem.modulus == problem.target
    row = ("row", packed)
    graph.add_node(row, color="row_valid" if valid else "row_invalid")
    ones = tuple(index for index, bit in enumerate(bits) if bit)
    for index in ones:
      graph.add_edge(row, ("feature", (index,)))
    for first, second in itertools.combinations(ones, 2):
      graph.add_edge(row, ("feature", (first, second)))
    graph.add_edge(row, ("feature", ()))
    if valid:
      # target is a unit, hence both residues are units.  A fiber is indexed by
      # its left residue; its right residue is target * left**-1.
      graph.add_edge(row, ("fiber", left))
  graph.graph.update({
    "modulus": problem.modulus,
    "target": problem.target,
    "left_basis": problem.left_basis,
    "right_basis": problem.right_basis,
    "variable_count": problem.n,
    "canonical_label_available": False,
  })
  return graph


def wl_prefilter_hash(graph: nx.Graph, iterations: int = 4) -> str:
  """Return a WL prefilter hash, never an equivalence/canonicality proof."""
  return nx.weisfeiler_lehman_graph_hash(
    graph, node_attr="color", iterations=iterations
  )


def graph_prefilter_signature(graph: nx.Graph) -> tuple:
  colors = Counter(data["color"] for _, data in graph.nodes(data=True))
  return (
    graph.number_of_nodes(),
    graph.number_of_edges(),
    tuple(sorted(colors.items())),
    wl_prefilter_hash(graph),
  )


def _refined_node_labels(graph: nx.Graph, iterations: int = 4) -> dict:
  """Stable WL node colors used only to accelerate the exact VF2++ proof."""
  labels = {
    node: str(data["color"]) for node, data in graph.nodes(data=True)
  }
  for _ in range(iterations):
    refined = {}
    for node in graph:
      description = repr((
        labels[node], tuple(sorted(labels[neighbor] for neighbor in graph[node]))
      )).encode("utf-8")
      refined[node] = hashlib.sha256(description).hexdigest()
    labels = refined
  return labels


def build_radix_inverse_graph(problem: FiberProblem) -> nx.Graph:
  """Build a compact rooted-cube factorization of the exact fiber system.

  Exact isomorphism of this graph permits coordinate permutations within each
  side and a whole-side swap.  Its inverse-match gadgets preserve the complete
  valid semantic-fiber partition.  A resulting mapping is expanded and checked
  against every vertex and edge of the full degree-two incidence graph.
  """
  graph = nx.Graph()
  sides = (
    ("left", problem.left_basis), ("right", problem.right_basis)
  )
  for side, basis in sides:
    anchor = ("side", side)
    graph.add_node(anchor, color="operand_side")
    for index in range(len(basis)):
      coordinate = ("radix_coordinate", side, index)
      graph.add_node(coordinate, color="radix_coordinate")
      graph.add_edge(anchor, coordinate)
    for packed in range(1 << len(basis)):
      word = ("side_word", side, packed)
      graph.add_node(word, color="side_word")
      graph.add_edge(anchor, word)
      bits = unpack_row(packed, len(basis))
      for index, bit in enumerate(bits):
        if bit:
          graph.add_edge(word, ("radix_coordinate", side, index))
    for residue in range(problem.modulus):
      if math.gcd(residue, problem.modulus) != 1:
        continue
      residue_node = ("unit_residue", side, residue)
      graph.add_node(residue_node, color="unit_residue")
      graph.add_edge(anchor, residue_node)
      for packed in range(1 << len(basis)):
        if _subset_residue(
            unpack_row(packed, len(basis)), basis, problem.modulus
        ) == residue:
          graph.add_edge(residue_node, ("side_word", side, packed))
  for left in range(problem.modulus):
    if math.gcd(left, problem.modulus) != 1:
      continue
    right = problem.target * pow(left, -1, problem.modulus) % problem.modulus
    match = ("inverse_match", left)
    graph.add_node(match, color="inverse_match")
    graph.add_edge(match, ("unit_residue", "left", left))
    graph.add_edge(match, ("unit_residue", "right", right))
  return graph


def _problem_from_graph(graph: nx.Graph) -> FiberProblem:
  return FiberProblem(
    int(graph.graph["modulus"]),
    tuple(map(int, graph.graph["left_basis"])),
    tuple(map(int, graph.graph["right_basis"])),
    int(graph.graph["target"]),
  )


def _global_coordinate(problem: FiberProblem, side: str, index: int) -> int:
  return index if side == "left" else len(problem.left_basis) + index


def _mapped_packed_row(
    packed: int, source: FiberProblem, target: FiberProblem,
    coordinate_mapping: Mapping[int, int],
) -> int:
  source_bits = unpack_row(packed, source.n)
  target_bits = [0] * target.n
  for index, bit in enumerate(source_bits):
    target_bits[coordinate_mapping[index]] = bit
  return sum(
    bit << (target.n - 1 - index)
    for index, bit in enumerate(target_bits)
  )


def _verify_expanded_mapping(
    source: nx.Graph, target: nx.Graph, mapping: Mapping[tuple, tuple],
) -> bool:
  if set(mapping) != set(source) or set(mapping.values()) != set(target):
    return False
  if any(
      source.nodes[node]["color"] != target.nodes[image]["color"]
      for node, image in mapping.items()
  ):
    return False
  mapped_edges = {
    frozenset((mapping[first], mapping[second]))
    for first, second in source.edges
  }
  target_edges = {frozenset(edge) for edge in target.edges}
  return mapped_edges == target_edges


def find_exact_equivalence(
    source: nx.Graph, target: nx.Graph,
) -> ExactEquivalence | None:
  """Prove equality by exact colored isomorphism after the WL prefilter."""
  if graph_prefilter_signature(source) != graph_prefilter_signature(target):
    return None
  source_problem = _problem_from_graph(source)
  target_problem = _problem_from_graph(target)
  compact_source = build_radix_inverse_graph(source_problem)
  compact_target = build_radix_inverse_graph(target_problem)
  if graph_prefilter_signature(compact_source) != graph_prefilter_signature(
      compact_target
  ):
    return None
  source_labels = _refined_node_labels(compact_source)
  target_labels = _refined_node_labels(compact_target)
  nx.set_node_attributes(compact_source, source_labels, "exact_match_color")
  nx.set_node_attributes(compact_target, target_labels, "exact_match_color")
  compact_mapping = nx.vf2pp_isomorphism(
    compact_source, compact_target, node_label="exact_match_color"
  )
  if compact_mapping is None:
    return None

  coordinate_mapping = {}
  for node, image in compact_mapping.items():
    if node[0] != "radix_coordinate":
      continue
    coordinate_mapping[
      _global_coordinate(source_problem, node[1], int(node[2]))
    ] = _global_coordinate(target_problem, image[1], int(image[2]))
  if set(coordinate_mapping) != set(range(source_problem.n)):
    return None

  mapping: dict[tuple, tuple] = {}
  for index, image in coordinate_mapping.items():
    mapping[("coordinate", index)] = ("coordinate", image)
  for feature in degree_two_features(source_problem.n):
    mapped_feature = tuple(sorted(coordinate_mapping[index] for index in feature))
    mapping[("feature", feature)] = ("feature", mapped_feature)
  for packed in range(1 << source_problem.n):
    mapping[("row", packed)] = (
      "row",
      _mapped_packed_row(
        packed, source_problem, target_problem, coordinate_mapping
      ),
    )
  for residue in range(source_problem.modulus):
    if math.gcd(residue, source_problem.modulus) != 1:
      continue
    image = compact_mapping[("unit_residue", "left", residue)]
    if image[1] == "left":
      target_left = int(image[2])
    else:
      target_right = int(image[2])
      target_left = (
        target_problem.target
        * pow(target_right, -1, target_problem.modulus)
        % target_problem.modulus
      )
    mapping[("fiber", residue)] = ("fiber", target_left)
  if not _verify_expanded_mapping(source, target, mapping):
    return None
  feature_mapping = {
    node[1]: image[1]
    for node, image in mapping.items()
    if node[0] == "feature"
  }
  row_mapping = {
    int(node[1]): int(image[1])
    for node, image in mapping.items()
    if node[0] == "row"
  }
  fiber_mapping = {
    int(node[1]): int(image[1])
    for node, image in mapping.items()
    if node[0] == "fiber"
  }
  return ExactEquivalence(mapping, feature_mapping, row_mapping, fiber_mapping)


def transport_coefficients(
    coefficients: Sequence[int | float],
    variable_count: int,
    equivalence: ExactEquivalence,
) -> tuple[int | float, ...]:
  """Transport coefficients through a proved feature-column permutation."""
  features = degree_two_features(variable_count)
  if len(coefficients) != len(features):
    raise ValueError(f"expected {len(features)} coefficients")
  target_by_feature: dict[Feature, int | float] = {}
  for feature, coefficient in zip(features, coefficients):
    target_by_feature[equivalence.feature_mapping[feature]] = coefficient
  if set(target_by_feature) != set(features):
    raise ValueError("equivalence does not preserve the degree-two feature set")
  return tuple(target_by_feature[feature] for feature in features)


def exhaustive_verify(
    problem: FiberProblem,
    coefficients: Sequence[int | float],
    *,
    coefficient_bound: int = 2,
) -> tuple[bool, str]:
  """Exhaustively verify nonnegativity, unit-fiber coverage, and separation."""
  features = degree_two_features(problem.n)
  if len(coefficients) != len(features):
    return False, "coefficient count mismatch"
  if max(map(abs, coefficients), default=0) > coefficient_bound:
    return False, "coefficient bound exceeded"
  split = len(problem.left_basis)
  covered: set[int] = set()
  units = {
    residue for residue in range(problem.modulus)
    if math.gcd(residue, problem.modulus) == 1
  }
  for packed in range(1 << problem.n):
    bits = unpack_row(packed, problem.n)
    values = (
      *bits,
      *(bits[first] * bits[second]
        for first in range(problem.n)
        for second in range(first + 1, problem.n)),
      1,
    )
    energy = sum(c * value for c, value in zip(coefficients, values))
    left = _subset_residue(bits[:split], problem.left_basis, problem.modulus)
    right = _subset_residue(bits[split:], problem.right_basis, problem.modulus)
    valid = left * right % problem.modulus == problem.target
    if energy < 0:
      return False, f"negative energy at row {packed}"
    if not valid and energy < 1:
      return False, f"invalid row {packed} has energy below one"
    if valid and energy == 0:
      covered.add(left)
  missing = units - covered
  if missing:
    return False, f"missing zero fibers {sorted(missing)}"
  return True, "verified"


def permute_coordinates(problem: FiberProblem) -> FiberProblem:
  """Deterministic nontrivial within-side coordinate permutation control."""
  return FiberProblem(
    problem.modulus,
    tuple(reversed(problem.left_basis)),
    tuple(reversed(problem.right_basis)),
    problem.target,
  )


def swap_sides(problem: FiberProblem) -> FiberProblem:
  return FiberProblem(
    problem.modulus, problem.right_basis, problem.left_basis, problem.target
  )


def paired_unit_scale(problem: FiberProblem, unit: int = 2) -> FiberProblem:
  unit %= problem.modulus
  if math.gcd(unit, problem.modulus) != 1:
    raise ValueError("scale must be a unit")
  inverse = pow(unit, -1, problem.modulus)

  def scale(basis: Sequence[int], multiplier: int) -> tuple[int, ...]:
    return tuple(
      (multiplier * weight) % problem.modulus or problem.modulus
      for weight in basis
    )

  return FiberProblem(
    problem.modulus,
    scale(problem.left_basis, unit),
    scale(problem.right_basis, inverse),
    problem.target,
  )


def _load_maxq2_positives(path: Path) -> list[tuple[FiberProblem, tuple[int, ...]]]:
  payload = json.loads(path.read_text(encoding="utf-8"))
  wanted = {11, 13, 17, 19}
  result = []
  for record in payload["entries"]:
    if int(record["modulus"]) not in wanted:
      continue
    problem = FiberProblem(
      int(record["modulus"]),
      tuple(map(int, record["left_basis"])),
      tuple(map(int, record["right_basis"])),
      int(record["target"]),
    )
    result.append((problem, tuple(map(int, record["coefficients"]))))
  if {problem.modulus for problem, _ in result} != wanted:
    raise ValueError("maxQ2 cache is missing a requested positive control")
  return sorted(result, key=lambda item: item[0].modulus)


def run_positive_controls(cache_path: Path) -> list[dict]:
  results = []
  transforms = (
    ("coordinate_permutation", permute_coordinates),
    ("side_swap", swap_sides),
    ("paired_unit_scaling", paired_unit_scale),
  )
  for problem, coefficients in _load_maxq2_positives(cache_path):
    source_graph = build_feature_fiber_graph(problem)
    source_ok, source_message = exhaustive_verify(problem, coefficients)
    if not source_ok:
      raise AssertionError(f"p={problem.modulus} source: {source_message}")
    for name, transform in transforms:
      transformed = transform(problem)
      target_graph = build_feature_fiber_graph(transformed)
      equivalent = find_exact_equivalence(source_graph, target_graph)
      transported_ok = False
      transported_message = "no exact equivalence"
      transported_maximum = None
      if equivalent is not None:
        transported = transport_coefficients(
          coefficients, problem.n, equivalent
        )
        transported_maximum = max(map(abs, transported), default=0)
        transported_ok, transported_message = exhaustive_verify(
          transformed, transported
        )
      results.append({
        "modulus": problem.modulus,
        "transformation": name,
        "wl_prefilter_equal": (
          graph_prefilter_signature(source_graph)
          == graph_prefilter_signature(target_graph)
        ),
        "exact_isomorphic": equivalent is not None,
        "transported_max_abs_coefficient": transported_maximum,
        "transport_exhaustively_verified": transported_ok,
        "transport_message": transported_message,
      })
  return results


def _load_p23_records(path: Path) -> list[dict]:
  records = [
    json.loads(line) for line in path.read_text(encoding="utf-8").splitlines()
    if line.strip()
  ]
  return [
    record for record in records
    if int(record.get("modulus", -1)) == 23
    and record.get("mode") == "product"
    and int(record.get("target", -1)) == 1
  ]


def classify_exact_graphs(
    records: Sequence[Mapping], *, time_limit: float,
) -> dict:
  """Classify p23 records using WL buckets followed by exact isomorphism."""
  started = time.perf_counter()
  classes: list[dict] = []
  bucket_classes: dict[tuple, list[int]] = {}
  processed = 0
  for record in records:
    if time.perf_counter() - started >= time_limit:
      break
    problem = FiberProblem(
      int(record["modulus"]),
      tuple(map(int, record["left_basis"])),
      tuple(map(int, record["right_basis"])),
      int(record["target"]),
    )
    graph = build_feature_fiber_graph(problem)
    signature = graph_prefilter_signature(graph)
    selected = None
    for class_index in bucket_classes.get(signature, ()):
      if find_exact_equivalence(classes[class_index]["graph"], graph) is not None:
        selected = class_index
        break
    member = {
      "pair_index": int(record.get("pair_index", processed)),
      "left_basis": list(problem.left_basis),
      "right_basis": list(problem.right_basis),
      "status": str(record.get("status", "unknown")),
    }
    if selected is None:
      selected = len(classes)
      classes.append({"graph": graph, "signature": signature, "members": []})
      bucket_classes.setdefault(signature, []).append(selected)
    classes[selected]["members"].append(member)
    processed += 1

  rendered_classes = []
  raw_homogeneous = 0
  feasibility_homogeneous = 0
  for index, item in enumerate(classes):
    statuses = sorted({member["status"] for member in item["members"]})
    feasibility = sorted({
      "unsat" if "unsat" in status else status for status in statuses
    })
    raw_homogeneous += len(statuses) == 1
    feasibility_homogeneous += len(feasibility) == 1
    rendered_classes.append({
      "class_index": index,
      "wl_prefilter_hash": item["signature"][-1],
      "statuses": statuses,
      "feasibility_statuses": feasibility,
      "members": item["members"],
    })
  class_count = len(classes)
  return {
    "input_records": len(records),
    "processed_records": processed,
    "complete": processed == len(records),
    "elapsed_seconds": time.perf_counter() - started,
    "wl_bucket_count": len(bucket_classes),
    "exact_class_count": class_count,
    "compression_fraction": (
      1.0 - class_count / processed if processed else 0.0
    ),
    "raw_status_homogeneous_classes": raw_homogeneous,
    "feasibility_status_homogeneous_classes": feasibility_homogeneous,
    "all_raw_status_homogeneous": raw_homogeneous == class_count,
    "all_feasibility_status_homogeneous": feasibility_homogeneous == class_count,
    "classes": rendered_classes,
  }


def _atomic_json(path: Path, payload: Mapping) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--maxq2-cache", type=Path, default=DEFAULT_MAXQ2_CACHE)
  parser.add_argument("--p23-records", type=Path, default=DEFAULT_P23)
  parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
  parser.add_argument(
    "--time-limit", type=float, default=120.0,
    help="wall-clock seconds allowed for the 55-record exact classification",
  )
  args = parser.parse_args()
  controls = run_positive_controls(args.maxq2_cache)
  p23 = classify_exact_graphs(
    _load_p23_records(args.p23_records), time_limit=args.time_limit
  )
  payload = {
    "schema": "cryptoqubo.maxq2-feature-fiber-graph-audit.v1",
    "canonical_label_available": False,
    "equivalence_rule": (
      "WL hash is a prefilter only; equality requires exact color-preserving "
      "NetworkX graph isomorphism"
    ),
    "proxy_pruning": False,
    "positive_controls": controls,
    "positive_controls_passed": all(
      row["exact_isomorphic"] and row["transport_exhaustively_verified"]
      for row in controls
    ),
    "p23_boundary_audit": p23,
  }
  _atomic_json(args.output_dir / "summary.json", payload)
  print(json.dumps({
    "output": str(args.output_dir / "summary.json"),
    "positive_controls_passed": payload["positive_controls_passed"],
    "p23_processed": p23["processed_records"],
    "p23_exact_classes": p23["exact_class_count"],
    "p23_compression_fraction": p23["compression_fraction"],
    "canonical_label_available": False,
  }, indent=2))


if __name__ == "__main__":
  main()

#!/usr/bin/env python3
"""Classify coefficient-graph structure in the verified max-Q=2 catalog.

This is the reverse lane of the max-Q=2 generator search.  A certificate is
viewed as a coefficient-coloured graph whose vertices are radix coordinates.
Two complete graphs are declared equivalent only by an exact coloured graph
isomorphism.  Small motif counts are deliberately reported as heuristics, not
as feasibility tests.

The graph contains two equally coloured operand anchors.  An isomorphism may
therefore exchange the complete left and right sides, but it cannot mix a
proper subset of their coordinates.  Variable nodes are coloured by their
linear coefficient and interaction edges by their quadratic coefficient.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import itertools
import json
from pathlib import Path
import sys
from typing import Iterable, Mapping, Sequence

import networkx as nx


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.generate_qubo_mod_maxq2_cache import (
  collect_candidates,
  verify_candidate,
)

DEFAULT_CATALOG = ROOT / "sat_qubo" / "data" / "qubo_mod_n_eq_k_maxQ2.json"
DEFAULT_OUTPUT = (
  ROOT / "research_results" / "maxq2_tournament" / "template_lane"
  / "coefficient_graph_report.json"
)


def split_coefficients(
    coefficients: Sequence[int], variable_count: int,
) -> tuple[tuple[int, ...], dict[tuple[int, int], int], int]:
  """Split CryptoQUBO's no-auxiliary coefficient ordering."""
  expected = variable_count + variable_count * (variable_count - 1) // 2 + 1
  if len(coefficients) != expected:
    raise ValueError(f"expected {expected} coefficients, got {len(coefficients)}")
  linear = tuple(map(int, coefficients[:variable_count]))
  pairs: dict[tuple[int, int], int] = {}
  cursor = variable_count
  for first in range(variable_count):
    for second in range(first + 1, variable_count):
      pairs[first, second] = int(coefficients[cursor])
      cursor += 1
  return linear, pairs, int(coefficients[-1])


def coefficient_graph(entry: Mapping) -> nx.Graph:
  """Return the exact side-swap-aware coefficient graph of one certificate."""
  left_width = len(entry["left_basis"])
  right_width = len(entry["right_basis"])
  variable_count = left_width + right_width
  linear, pairs, constant = split_coefficients(
    entry["coefficients"], variable_count
  )
  graph = nx.Graph(
    modulus=int(entry["modulus"]),
    constant=constant,
    left_width=left_width,
    right_width=right_width,
  )
  graph.add_node("side:left", kind="anchor", color="operand")
  graph.add_node("side:right", kind="anchor", color="operand")
  for index, coefficient in enumerate(linear):
    name = f"v:{index}"
    graph.add_node(
      name, kind="variable", color=f"linear:{coefficient}", linear=coefficient
    )
    anchor = "side:left" if index < left_width else "side:right"
    graph.add_edge(name, anchor, color="membership")
  for (first, second), coefficient in pairs.items():
    if coefficient:
      graph.add_edge(
        f"v:{first}", f"v:{second}", color=f"quadratic:{coefficient}"
      )
  return graph


def graph_hash(graph: nx.Graph) -> str:
  """WL pre-hash.  Equality of this value is not treated as equivalence."""
  return nx.weisfeiler_lehman_graph_hash(
    graph, node_attr="color", edge_attr="color", iterations=4
  )


def exactly_isomorphic(first: nx.Graph, second: nx.Graph) -> bool:
  if int(first.graph["constant"]) != int(second.graph["constant"]):
    return False
  node_match = nx.algorithms.isomorphism.categorical_node_match("color", None)
  edge_match = nx.algorithms.isomorphism.categorical_edge_match("color", None)
  return nx.is_isomorphic(
    first, second, node_match=node_match, edge_match=edge_match
  )


def exact_classes(entries: Sequence[Mapping]) -> list[list[int]]:
  """Partition entries by exact graph isomorphism after a cheap WL bucket."""
  graphs = [coefficient_graph(entry) for entry in entries]
  buckets: dict[tuple[str, int], list[int]] = defaultdict(list)
  for index, graph in enumerate(graphs):
    buckets[graph_hash(graph), int(graph.graph["constant"])].append(index)
  classes: list[list[int]] = []
  for bucket in buckets.values():
    representatives: list[int] = []
    bucket_classes: list[list[int]] = []
    for index in bucket:
      for position, representative in enumerate(representatives):
        if exactly_isomorphic(graphs[index], graphs[representative]):
          bucket_classes[position].append(index)
          break
      else:
        representatives.append(index)
        bucket_classes.append([index])
    classes.extend(bucket_classes)
  return classes


def _motif_encoding(
    order: Sequence[int], sides: Sequence[int], linear: Sequence[int],
    pairs: Mapping[tuple[int, int], int],
) -> tuple[int, ...]:
  encoded = [sum(sides[index] == 0 for index in order)]
  encoded.extend(linear[index] for index in order)
  for offset, first in enumerate(order):
    for second in order[offset + 1:]:
      encoded.append(pairs.get(tuple(sorted((first, second))), 0))
  return tuple(encoded)


def canonical_motif(
    subset: Sequence[int], sides: Sequence[int], linear: Sequence[int],
    pairs: Mapping[tuple[int, int], int],
) -> str:
  """Exact canonical key under within-side permutations and whole-side swap."""
  left = tuple(index for index in subset if sides[index] == 0)
  right = tuple(index for index in subset if sides[index] == 1)
  encodings: list[tuple[int, ...]] = []
  for left_order in itertools.permutations(left):
    for right_order in itertools.permutations(right):
      encodings.append(_motif_encoding(
        left_order + right_order, sides, linear, pairs
      ))
  # Swapping the complete sides is sound for fixed-product target one.
  swapped_sides = tuple(1 - side for side in sides)
  for right_order in itertools.permutations(right):
    for left_order in itertools.permutations(left):
      encodings.append(_motif_encoding(
        right_order + left_order, swapped_sides, linear, pairs
      ))
  return ",".join(map(str, min(encodings)))


def motif_counts(entry: Mapping, sizes: Iterable[int] = (2, 3, 4)) -> Counter:
  left_width = len(entry["left_basis"])
  variable_count = left_width + len(entry["right_basis"])
  sides = tuple(0 if index < left_width else 1 for index in range(variable_count))
  linear, pairs, _constant = split_coefficients(
    entry["coefficients"], variable_count
  )
  counts: Counter = Counter()
  for size in sizes:
    for subset in itertools.combinations(range(variable_count), int(size)):
      counts[f"{size}:{canonical_motif(subset, sides, linear, pairs)}"] += 1
  return counts


def analyze(entries: Sequence[Mapping]) -> dict:
  classes = exact_classes(entries)
  entry_motifs = [motif_counts(entry) for entry in entries]
  modulus_motifs: dict[str, Counter] = defaultdict(Counter)
  modulus_entry_counts: Counter = Counter()
  for entry, counts in zip(entries, entry_motifs):
    modulus = str(int(entry["modulus"]))
    modulus_motifs[modulus].update(counts)
    modulus_entry_counts[modulus] += 1
  shared = set.intersection(*(set(counts) for counts in modulus_motifs.values()))
  common = sorted(
    (
      {
        "motif": motif,
        "minimum_multiplicity": min(
          counts[motif] for counts in entry_motifs if motif in counts
        ),
        "multiplicity_by_modulus": {
          modulus: counts[motif]
          for modulus, counts in modulus_motifs.items()
        },
        "certificate_support": sum(motif in counts for counts in entry_motifs),
        "certificate_support_fraction": (
          sum(motif in counts for counts in entry_motifs) / len(entries)
        ),
      }
      for motif in shared
    ),
    key=lambda row: (
      -row["certificate_support_fraction"],
      -row["minimum_multiplicity"],
      row["motif"],
    ),
  )
  return {
    "status": "heuristic-structure-report",
    "warning": (
      "Only exact_classes are sound equivalence classes. Motifs and WL hashes "
      "are ranking evidence and must never prune or certify feasibility."
    ),
    "entry_count": len(entries),
    "moduli": [int(entry["modulus"]) for entry in entries],
    "certificate_count_by_modulus": dict(modulus_entry_counts),
    "exact_class_count": len(classes),
    "exact_classes": [
      [int(entries[index]["modulus"]) for index in members]
      for members in classes
    ],
    "common_motif_count": len(common),
    "top_common_motifs": common[:40],
    "graph_summaries": [
      {
        "modulus": int(entry["modulus"]),
        "left_width": len(entry["left_basis"]),
        "right_width": len(entry["right_basis"]),
        "constant": split_coefficients(
          entry["coefficients"],
          len(entry["left_basis"]) + len(entry["right_basis"]),
        )[2],
        "wl_prefilter_hash": graph_hash(coefficient_graph(entry)),
        "motif_count": sum(motif_counts(entry).values()),
      }
      for entry in entries
    ],
  }


def load_entries(
    catalog: Path, moduli: Sequence[int], all_observed: bool,
) -> list[dict]:
  selected_moduli = set(map(int, moduli))
  if not all_observed:
    payload = json.loads(catalog.read_text(encoding="utf-8"))
    return [
      entry for entry in payload["entries"]
      if int(entry["modulus"]) in selected_moduli
    ]

  observed = collect_candidates(active_cache=catalog)
  selected: list[dict] = []
  seen: set[tuple] = set()
  for modulus in sorted(selected_moduli):
    for candidate in observed.get(modulus, ()):
      key = (
        modulus,
        tuple(candidate["left_basis"]),
        tuple(candidate["right_basis"]),
        tuple(candidate["coefficients"]),
      )
      if key in seen:
        continue
      seen.add(key)
      verify_candidate(candidate)
      selected.append(dict(candidate))
  return selected


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--catalog", type=Path, default=DEFAULT_CATALOG)
  parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
  parser.add_argument(
    "--moduli", type=int, nargs="*", default=(11, 13, 17, 19),
    help="verified catalog moduli used for the initial transfer census",
  )
  parser.add_argument(
    "--all-observed", action="store_true",
    help="include every distinct exhaustively verified research certificate",
  )
  args = parser.parse_args()
  selected = load_entries(args.catalog, args.moduli, args.all_observed)
  missing = sorted(set(args.moduli) - {int(e["modulus"]) for e in selected})
  if missing:
    raise SystemExit(f"catalog has no selected entries for moduli {missing}")
  report = analyze(selected)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({
    "output": str(args.output),
    "entries": report["entry_count"],
    "exact_classes": report["exact_class_count"],
    "common_motifs": report["common_motif_count"],
  }))


if __name__ == "__main__":
  main()

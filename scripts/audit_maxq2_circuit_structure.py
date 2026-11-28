#!/usr/bin/env python3
"""Audit whether observed max-Q2 leaves already expose circuit-like graphs.

An interaction graph is not itself a circuit: every undirected graph admits an
acyclic orientation after choosing a total order.  This audit therefore reports
only invariant graph evidence (density, cycle rank, and a treewidth upper
bound) and explicitly refuses to label an orientation as a functional DAG.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
import sys

import networkx as nx


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.construct_minimum_modular_feasibility_tree import (
  known_certificates_at,
)


def interaction_graph(certificate: dict) -> nx.Graph:
  variable_count = len(certificate["left_basis"]) + len(
    certificate["right_basis"]
  )
  coefficients = tuple(map(int, certificate["coefficients"]))
  graph = nx.Graph()
  graph.add_nodes_from(range(variable_count))
  cursor = variable_count
  for first in range(variable_count):
    for second in range(first + 1, variable_count):
      coefficient = coefficients[cursor]
      if coefficient:
        graph.add_edge(first, second, coefficient=coefficient)
      cursor += 1
  return graph


def audit_certificate(certificate: dict) -> dict:
  graph = interaction_graph(certificate)
  treewidth_upper, _decomposition = nx.approximation.treewidth_min_fill_in(
    graph
  )
  components = nx.number_connected_components(graph)
  cycle_rank = graph.number_of_edges() - graph.number_of_nodes() + components
  return {
    "left_basis": certificate["left_basis"],
    "right_basis": certificate["right_basis"],
    "variables": graph.number_of_nodes(),
    "quadratic_nnz": graph.number_of_edges(),
    "maximum_degree": max(dict(graph.degree()).values(), default=0),
    "connected_components": components,
    "cycle_rank": cycle_rank,
    "forest": cycle_rank == 0,
    "chordal": nx.is_chordal(graph),
    "bipartite": nx.is_bipartite(graph),
    "treewidth_min_fill_upper_bound": int(treewidth_upper),
    "has_designated_internal_state": bool(certificate.get("auxiliary_bits", 0)),
  }


def build_report(moduli: tuple[int, ...]) -> dict:
  reports = []
  for modulus in moduli:
    certificates = [
      certificate for certificate in known_certificates_at(modulus)
      if certificate["max_abs_coefficient"] <= 2
    ]
    rows = [audit_certificate(certificate) for certificate in certificates]
    reports.append({
      "modulus": modulus,
      "certificate_count": len(rows),
      "forest_count": sum(row["forest"] for row in rows),
      "all_have_designated_internal_state": all(
        row["has_designated_internal_state"] for row in rows
      ) if rows else False,
      "quadratic_nnz_range": (
        [min(row["quadratic_nnz"] for row in rows),
         max(row["quadratic_nnz"] for row in rows)] if rows else None
      ),
      "cycle_rank_range": (
        [min(row["cycle_rank"] for row in rows),
         max(row["cycle_rank"] for row in rows)] if rows else None
      ),
      "treewidth_upper_bound_range": (
        [min(row["treewidth_min_fill_upper_bound"] for row in rows),
         max(row["treewidth_min_fill_upper_bound"] for row in rows)]
        if rows else None
      ),
      "certificates": rows,
    })
  return {
    "format": "cryptoqubo.maxq2-circuit-structure-audit.v1",
    "conclusion": (
      "Observed max-Q2 leaves are coupled quadratic constraint systems, not "
      "already-exposed functional circuit DAGs. Acyclic orientation alone is "
      "vacuous; circuit extraction requires a local functional gadget "
      "decomposition and designated intermediate state."
    ),
    "moduli": reports,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--moduli", type=int, nargs="+", default=(17, 19))
  parser.add_argument(
    "--output", type=Path,
    default=Path(
      "research_results/maxq2_tournament/circuit_structure_audit/report.json"
    ),
  )
  args = parser.parse_args()
  report = build_report(tuple(args.moduli))
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    "output": str(args.output),
    "summary": [
      {
        key: row[key] for key in (
          "modulus", "certificate_count", "forest_count",
          "quadratic_nnz_range", "cycle_rank_range",
          "treewidth_upper_bound_range",
        )
      }
      for row in report["moduli"]
    ],
  }, indent=2))


if __name__ == "__main__":
  main()

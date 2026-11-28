#!/usr/bin/env python3
"""Preflight dyadic Möbius leaves against D-Wave working graphs.

The script never submits a sampling problem.  It either obtains a QPU's
working graph and coefficient ranges from the Solver API or constructs an
ideal Pegasus/Zephyr comparison graph, runs seeded minorminer searches, and
audits the embedded Ising coefficients for several chain strengths.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass
import json
import math
from pathlib import Path
import statistics
import sys
import time
from typing import Any, Iterable

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

import dimod
from dwave.embedding import embed_bqm, is_valid_embedding
from dwave.embedding.chain_strength import uniform_torque_compensation
from dwave.graphs import pegasus_graph, zephyr_graph
import minorminer
import networkx as nx

@dataclass(frozen=True)
class HardwareProfile:
  name: str
  topology: str
  nodes: int
  edges: int
  maximum_degree: int
  h_range: tuple[float, float]
  j_range: tuple[float, float]
  extended_j_range: tuple[float, float] | None
  per_qubit_coupling_range: tuple[float, float] | None
  source: str


def _pair(value: Any, fallback: tuple[float, float]) -> tuple[float, float]:
  if value is None:
    return fallback
  return float(value[0]), float(value[1])


def _actual_qpu_graph(
    solver_name: str | None,
) -> tuple[nx.Graph, HardwareProfile]:
  from dwave.cloud import Client

  with Client.from_config(client="qpu") as client:
    filters = {"name": solver_name} if solver_name else {}
    solvers = client.get_solvers(**filters)
    if not solvers:
      raise RuntimeError("no matching online QPU solver is available")
    # Prefer higher connectivity, then more active couplers and qubits.
    solver = max(
      solvers,
      key=lambda item: (
        max((len(item.adjacency[node]) for node in item.nodes), default=0),
        len(item.edges),
        len(item.nodes),
      ),
    )
    graph = nx.Graph()
    graph.add_nodes_from(solver.nodes)
    graph.add_edges_from(solver.edges)
    properties = solver.properties
    topology = properties.get("topology", {}).get("type", "unknown")
    extended = properties.get("extended_j_range")
    coupling = properties.get("per_qubit_coupling_range")
    return graph, HardwareProfile(
      name=solver.id,
      topology=topology,
      nodes=graph.number_of_nodes(),
      edges=graph.number_of_edges(),
      maximum_degree=max(dict(graph.degree()).values(), default=0),
      h_range=_pair(properties.get("h_range"), (-4.0, 4.0)),
      j_range=_pair(properties.get("j_range"), (-1.0, 1.0)),
      extended_j_range=(
        _pair(extended, (-2.0, 1.0)) if extended is not None else None
      ),
      per_qubit_coupling_range=(
        _pair(coupling, (-math.inf, math.inf))
        if coupling is not None else None
      ),
      source="D-Wave Solver API working graph",
    )


def _ideal_graph(name: str) -> tuple[nx.Graph, HardwareProfile]:
  if name == "zephyr12":
    graph = zephyr_graph(12)
    profile = HardwareProfile(
      name="ideal_zephyr12",
      topology="zephyr",
      nodes=graph.number_of_nodes(),
      edges=graph.number_of_edges(),
      maximum_degree=max(dict(graph.degree()).values()),
      h_range=(-6.0, 6.0),
      j_range=(-1.0, 1.0),
      extended_j_range=(-2.0, 1.0),
      per_qubit_coupling_range=None,
      source="ideal topology; nominal Advantage2 ranges",
    )
  elif name == "pegasus16":
    graph = pegasus_graph(16)
    profile = HardwareProfile(
      name="ideal_pegasus16",
      topology="pegasus",
      nodes=graph.number_of_nodes(),
      edges=graph.number_of_edges(),
      maximum_degree=max(dict(graph.degree()).values()),
      h_range=(-4.0, 4.0),
      j_range=(-1.0, 1.0),
      extended_j_range=(-2.0, 1.0),
      per_qubit_coupling_range=None,
      source="ideal topology; nominal Advantage ranges",
    )
  else:
    raise ValueError(f"unknown ideal topology {name!r}")
  return graph, profile


def _logical_bqm(exponent: int) -> tuple[nx.Graph, dimod.BinaryQuadraticModel]:
  # Keep this construction-specific dependency lazy.  The graph/profile and
  # embedding-audit helpers in this module are also reused by other exact
  # compilers, which should not need the sparse Mobius constructor merely to
  # import those helpers.
  from sat_qubo.modular_qubo import (
    direct_power_of_two_unit_product_qubo_q2_sparse,
  )

  problem, encoding = direct_power_of_two_unit_product_qubo_q2_sparse(
    exponent, 1
  )
  linear: dict[int, float] = {}
  quadratic: dict[tuple[int, int], float] = {}
  graph = nx.Graph()
  graph.add_nodes_from(range(problem.n))
  for first, second, value in encoding.sparse_terms:
    if first == second:
      linear[first] = float(value)
    else:
      quadratic[first, second] = float(value)
      graph.add_edge(first, second)
  return graph, dimod.BinaryQuadraticModel(
    linear, quadratic, float(encoding.sparse_constant), dimod.BINARY
  )


def _complete_isolates(
    embedding: dict[int, list[int]],
    source: nx.Graph,
    target: nx.Graph,
) -> None:
  used = {qubit for chain in embedding.values() for qubit in chain}
  available = iter(node for node in target if node not in used)
  for variable in source:
    if variable not in embedding:
      if source.degree(variable):
        continue
      qubit = next(available)
      embedding[variable] = [qubit]
      used.add(qubit)


def _percentile(values: list[int], fraction: float) -> float:
  ordered = sorted(values)
  if not ordered:
    return 0.0
  position = fraction * (len(ordered) - 1)
  low = math.floor(position)
  high = math.ceil(position)
  if low == high:
    return float(ordered[low])
  return ordered[low] + (ordered[high] - ordered[low]) * (position - low)


def _embedded_metrics(
    logical_spin: dimod.BinaryQuadraticModel,
    embedding: dict[int, list[int]],
    target: nx.Graph,
    profile: HardwareProfile,
    chain_strength: float,
) -> dict[str, Any]:
  physical = embed_bqm(
    logical_spin,
    embedding,
    target,
    chain_strength=chain_strength,
  )
  h_values = list(physical.linear.values()) or [0.0]
  j_values = list(physical.quadratic.values()) or [0.0]
  incident = {node: 0.0 for node in physical.variables}
  for (first, second), value in physical.quadratic.items():
    incident[first] += value
    incident[second] += value
  extended = profile.extended_j_range or profile.j_range
  required_scale = max(
    max(h_values) / profile.h_range[1] if profile.h_range[1] else 0,
    abs(min(h_values)) / abs(profile.h_range[0]) if profile.h_range[0] else 0,
    max(j_values) / extended[1] if extended[1] else 0,
    abs(min(j_values)) / abs(extended[0]) if extended[0] else 0,
    1.0,
  )
  coupling_range = profile.per_qubit_coupling_range
  coupling_violation = None
  if coupling_range is not None:
    coupling_violation = any(
      value < coupling_range[0] or value > coupling_range[1]
      for value in incident.values()
    )
  return {
    "chain_strength": chain_strength,
    "physical_variables": len(physical.variables),
    "physical_couplers": len(physical.quadratic),
    "maximum_abs_h": max(map(abs, h_values)),
    "minimum_j": min(j_values),
    "maximum_j": max(j_values),
    "minimum_incident_j_sum": min(incident.values(), default=0.0),
    "maximum_incident_j_sum": max(incident.values(), default=0.0),
    "required_hardware_downscale": required_scale,
    "per_qubit_coupling_range_violation": coupling_violation,
  }


def _embedding_record(
    exponent: int,
    source: nx.Graph,
    logical_binary: dimod.BinaryQuadraticModel,
    target: nx.Graph,
    profile: HardwareProfile,
    embedding: dict[int, list[int]],
    seed: int,
    elapsed: float,
) -> dict[str, Any]:
  _complete_isolates(embedding, source, target)
  valid = is_valid_embedding(embedding, source.edges, target.edges)
  lengths = [len(embedding[node]) for node in source if node in embedding]
  used = {qubit for chain in embedding.values() for qubit in chain}
  logical_spin = logical_binary.change_vartype(dimod.SPIN, inplace=False)
  torque = float(uniform_torque_compensation(
    logical_spin, embedding=embedding
  )) if valid else math.nan
  strengths = sorted({1.0, 2.0, round(torque, 12)}) if valid else []
  degree = dict(source.degree())
  return {
    "exponent": exponent,
    "logical_variables": source.number_of_nodes(),
    "logical_couplers": source.number_of_edges(),
    "logical_maximum_degree": max(degree.values(), default=0),
    "seed": seed,
    "elapsed_seconds": elapsed,
    "valid": valid,
    "mapped_variables": len(embedding),
    "physical_qubits_used": len(used),
    "target_occupancy": len(used) / target.number_of_nodes(),
    "minimum_chain": min(lengths, default=0),
    "mean_chain": statistics.fmean(lengths) if lengths else 0.0,
    "median_chain": statistics.median(lengths) if lengths else 0.0,
    "p95_chain": _percentile(lengths, 0.95),
    "maximum_chain": max(lengths, default=0),
    "singleton_chains": sum(length == 1 for length in lengths),
    "uniform_torque_chain_strength": torque,
    "embedded_ising": [
      _embedded_metrics(
        logical_spin, embedding, target, profile, strength
      )
      for strength in strengths
    ],
    "embedding": {
      str(variable): list(chain)
      for variable, chain in embedding.items()
    } if valid else None,
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--minimum-exponent", type=int, default=24)
  parser.add_argument("--maximum-exponent", type=int, default=30)
  parser.add_argument("--topology", choices=("zephyr12", "pegasus16"),
                      default="zephyr12")
  parser.add_argument("--qpu", action="store_true",
                      help="use a Solver-API working graph; never sample")
  parser.add_argument("--solver", help="exact QPU solver name")
  parser.add_argument("--seeds", type=int, default=3)
  parser.add_argument("--seed-base", type=int, default=24000)
  parser.add_argument("--timeout", type=int, default=120)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--output", type=Path,
                      default=Path("research_results/dwave_mobius/embedding_report.json"))
  args = parser.parse_args()
  if not 13 <= args.minimum_exponent <= args.maximum_exponent <= 40:
    parser.error("require 13 <= minimum <= maximum <= 40")
  target, profile = (
    _actual_qpu_graph(args.solver) if args.qpu
    else _ideal_graph(args.topology)
  )
  payload: dict[str, Any] = {
    "schema": "cryptoqubo.dwave_mobius_embedding_report.v1",
    "sampling_submitted": False,
    "hardware": asdict(profile),
    "parameters": {
      "minimum_exponent": args.minimum_exponent,
      "maximum_exponent": args.maximum_exponent,
      "seeds": args.seeds,
      "timeout": args.timeout,
      "threads": args.threads,
    },
    "records": [],
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  for exponent in range(args.minimum_exponent, args.maximum_exponent + 1):
    source, logical = _logical_bqm(exponent)
    found = False
    for trial in range(args.seeds):
      seed = args.seed_base + 100 * exponent + trial
      started = time.perf_counter()
      embedding, valid = minorminer.find_embedding(
        source,
        target,
        timeout=args.timeout,
        tries=20,
        threads=args.threads,
        random_seed=seed,
        chainlength_patience=40,
        max_no_improvement=20,
        return_overlap=True,
      )
      elapsed = time.perf_counter() - started
      record = _embedding_record(
        exponent, source, logical, target, profile,
        dict(embedding), seed, elapsed,
      )
      # minorminer's validity flag excludes isolated logical nodes, which are
      # completed above; require the independent Ocean validation instead.
      record["minorminer_valid_before_isolate_completion"] = bool(valid)
      payload["records"].append(record)
      args.output.write_text(json.dumps(payload, indent=2), encoding="utf-8")
      summary = {key: record[key] for key in (
        "exponent", "seed", "valid", "physical_qubits_used",
        "mean_chain", "p95_chain", "maximum_chain",
      )}
      print(json.dumps(summary), flush=True)
      if record["valid"]:
        found = True
        break
    if not found:
      break
  print(json.dumps({
    "output": str(args.output),
    "sampling_submitted": False,
    "records": len(payload["records"]),
  }))


if __name__ == "__main__":
  main()

#!/usr/bin/env python3
"""Certify and optimize chain weights on existing CRT embeddings, offline."""

from __future__ import annotations

import argparse
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
import json
import math
from pathlib import Path
import sys

if __package__ in (None, ""):
  sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import dimod
from dwave.embedding import embed_bqm
from dwave.embedding.chain_strength import uniform_torque_compensation
from dwave.system.coupling_groups import coupling_groups
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

from scripts.analyze_dwave_single_leaf_factoring import (
  _ideal_graph,
  best_coupler_sign_gauge,
  embedded_ising_scale,
)
from scripts.replay_dwave_crt_witness_margins import (
  logical_neighborhood,
  rebuild_embedded_model,
)


def edge(u, v):
  return frozenset((u, v))


def joint_external_bound(left, right):
  """Minimize the L1 norm of a convex mixture of the two repair costs."""
  # Costs, apart from the shared chain energy, are -s*left and +s*right.
  # For any spin assignment the cheaper of them costs no more than their
  # convex mixture. Its L1 norm bounds it for either broken orientation.
  slope = 0
  jumps = defaultdict(Fraction)
  for v in left.keys() | right.keys():
    b = right.get(v, 0)
    d = -left.get(v, 0) - b
    slope += d if b > 0 else -d if b < 0 else abs(d)
    if b * (b + d) < 0:
      jumps[Fraction(-b) / d] += 2 * abs(d)
  bound = sum(map(abs, right.values()))
  if slope >= 0:
    return bound
  previous = 0
  for root, jump in sorted(jumps.items()):
    bound += (root - previous) * slope
    slope += jump
    if slope >= 0:
      return bound
    previous = root
  return sum(map(abs, left.values()))


def cut_obligations(unit, embedding):
  """Return internal edge lists and exact external costs per unoriented cut.

  All spins on the side being flipped agree. Even for arbitrary outside
  spins, the worst possible adverse energy change is bounded by twice the
  sum of the absolute aggregate field and per-outside-spin coefficients.
  Either side can be flipped to repair the given chain.
  """
  if unit.vartype != dimod.SPIN:
    raise ValueError("expected SPIN model")
  owner = {u: i for i, chain in enumerate(embedding.values()) for u in chain}
  if len(owner) != sum(map(len, embedding.values())) or set(owner) != set(unit.variables):
    raise ValueError("chains must partition the physical variables")
  internal, external = {}, {}
  for (u, v), val in unit.quadratic.items():
    if owner[u] == owner[v]:
      if val != -1:
        raise ValueError("expected unit-strength ferromagnetic couplers")
      internal[edge(u, v)] = len(internal)
    elif val:
      external[edge(u, v)] = float(val)

  def external_coefficients(side, chain_set):
    totals = defaultdict(Fraction)
    for u in side:
      totals[None] += Fraction(float(unit.linear[u]))
      for v, value in unit.adj[u].items():
        if v not in chain_set:
          totals[v] += Fraction(float(value))
    return totals

  obligations = []
  for chain in embedding.values():
    anchor, *rest = chain
    chain_set = set(chain)
    # Exactly one side of every nontrivial cut contains the anchor.
    for size in range(len(rest)):
      for subset in combinations(rest, size):
        left = {anchor, *subset}
        right = chain_set - left
        crossing = tuple(internal[edge(u, v)] for u in left for v in unit.adj[u]
                         if v in right)
        if not crossing:
          raise ValueError("disconnected chain")
        obligations.append((crossing, joint_external_bound(
          external_coefficients(left, chain_set), external_coefficients(right, chain_set),
        )))
  return internal, external, obligations


def with_chain_weights(unit, internal, strengths):
  result = unit.copy()
  for pair, i in internal.items():
    u, v = tuple(pair)
    strength = float(strengths[i])
    result.set_quadratic(u, v, -strength)
    result.offset += strength - 1.0
  return result


def minimum_repair_bound(obligations, weights):
  """Exact from the binary-float external allocation and submitted weights."""
  exact = tuple(Fraction(float(weight)) for weight in weights)
  return min((2 * (sum(exact[i] for i in cut) - cost)
              for cut, cost in obligations), default=None)


def optimize_chain_weights(unit, embedding, graph, profile, *, repair_margin=1,
                           cut_data=None):
  """Minimize the hardware divisor subject to sufficient chain-cut margins.

  Nonchain terms and the selected gauge are fixed. The LP includes field,
  signed coupler, and aggregate limits. Quantized weights are independently
  checked against exact static repair obligations after solving.
  """
  if repair_margin <= 0 or not math.isfinite(repair_margin):
    raise ValueError("repair margin must be finite and positive")
  internal, external, obligations = (
    cut_data if cut_data is not None else cut_obligations(unit, embedding)
  )
  margin = Fraction(repair_margin) / 2
  d_index = len(internal)
  row_index, col_index, data, rhs = [], [], [], []

  def add(terms, bound):
    for i, value in terms.items():
      row_index.append(len(rhs))
      col_index.append(i)
      data.append(value)
    rhs.append(float(bound))

  # Includes exactly the field and individual nonchain-coupler lower bound.
  fixed = with_chain_weights(unit, internal, [0] * d_index)
  fixed_scale = embedded_ising_scale(fixed, graph, profile)["autoscale_factors"]
  add({d_index: -1}, -max(fixed_scale["fields"], fixed_scale["couplers"]))
  low, _ = profile.extended_j_range or profile.j_range
  for i in internal.values():
    add({i: 1, d_index: low}, 0)
  for cut, cost in obligations:
    add(dict.fromkeys(cut, -1), -(cost + margin))

  limits = profile.per_group_coupling_range
  if limits is not None:
    if graph.graph.get("family") != "zephyr":
      raise ValueError("coupling groups require the Zephyr working graph")
    groups = (tuple(edge(u, v) for u, v in group)
              for group in coupling_groups(graph.subgraph(unit.variables)))
  else:
    limits = profile.per_qubit_coupling_range
    groups = (tuple(edge(u, v) for v in unit.adj[u]) for u in unit.variables)
  if limits is not None:
    for group in groups:
      fixed_sum = sum(external.get(pair, 0.0) for pair in group)
      varying = [internal[pair] for pair in group if pair in internal]
      add({**dict.fromkeys(varying, -1), d_index: -limits[1]}, -fixed_sum)
      add({**dict.fromkeys(varying, 1), d_index: limits[0]}, fixed_sum)

  matrix = coo_matrix((data, (row_index, col_index)),
                      shape=(len(rhs), d_index + 1)).tocsc()
  result = linprog([0.0] * d_index + [1.0], A_ub=matrix, b_ub=rhs,
                   bounds=(0, None), method="highs")
  if not result.success:
    raise RuntimeError(f"chain optimization failed: {result.message}")

  grid = 2**12
  # Every cut crosses at least one edge, and every rounded edge gets at
  # least one grid unit of headroom against numeric LP tolerance.
  optimized = [(math.ceil(max(0.0, v) * grid) + 1) / grid
               for v in result.x[:d_index]]
  uniform = max(((cost + margin) / len(cut) for cut, cost in obligations),
                default=Fraction(0))
  uniform_rounded = math.ceil(uniform * grid) / grid
  rows = {}
  for label, weights in (("certified_uniform", [uniform_rounded] * d_index),
                         ("certified_per_edge", optimized)):
    bound = minimum_repair_bound(obligations, weights)
    if bound is not None and bound < 2 * margin:
      raise RuntimeError("exact repair-margin recheck failed")
    rows[label] = {
      **embedded_ising_scale(with_chain_weights(unit, internal, weights),
                             graph, profile),
      "minimum_strength": min(weights, default=0),
      "maximum_strength": max(weights, default=0),
      "guaranteed_raw_repair_margin": float(bound) if bound is not None else None,
    }
    if label == "certified_per_edge":
      rows[label]["edge_strengths"] = [
        [*sorted(pair), weights[i]] for pair, i in internal.items()
      ]
  return {
    "chain_edges": d_index,
    "chain_cuts": len(obligations),
    "lp_divisor_before_rounding": float(result.fun),
    **rows,
  }


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("references", nargs="+", type=Path)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  graph, profile = _ideal_graph()
  records = []
  for path in args.references:
    source = json.loads(path.read_text(encoding="utf-8"))
    if source["hardware"]["name"] != profile.name:
      raise ValueError(f"not an ideal-Zephyr report: {path}")
    parameters = source.get("parameters", {})
    for record in source["records"]:
      if not record.get("valid_embedding"):
        continue
      cap = record.get("requested_maxQ", parameters.get("maximum_abs_coefficient"))
      if cap != 64:
        continue
      spin, embedding, witness, metrics = rebuild_embedded_model(
        record, graph,
        carry_save=parameters.get("carry_save_catalog_adapters", False),
        blocksize=parameters.get("blocksize", 4),
        cap=cap,
      )
      unit = embed_bqm(spin, embedding, graph, chain_strength=1.0)
      gauged, flipped, _ = best_coupler_sign_gauge(unit, embedding, profile)
      # No witness is passed into the gauges or the optimization.
      strengths = float(uniform_torque_compensation(spin, embedding=embedding))
      gauges = {}
      excitation = logical_neighborhood(spin, witness)["minimum_positive_energy"]
      internal, external, obligations = cut_obligations(unit, embedding)
      bound = minimum_repair_bound(obligations, [strengths] * len(internal))
      for label, physical in (("original", unit), ("coupler_gauge", gauged)):
        # A chain-preserving gauge only changes signs of the two external
        # coefficient vectors in common; their mixture norms are identical.
        physical_external = {pair: physical.get_quadratic(*pair) for pair in external}
        plan = optimize_chain_weights(
          physical, embedding, graph, profile,
          cut_data=(internal, physical_external, obligations),
        )
        plan["uniform_torque"] = {
          **embedded_ising_scale(with_chain_weights(
            physical, internal, [strengths] * len(internal),
          ), graph, profile),
          "chain_strength": strengths,
          "guaranteed_raw_repair_margin": float(bound) if bound is not None else None,
        }
        for key in ("uniform_torque", "certified_uniform", "certified_per_edge"):
          row = plan[key]
          divisor = row["autoscale_divisor"]
          row["normalized_repair_bound"] = (
            row["guaranteed_raw_repair_margin"] / divisor if bound is not None else None
          )
          row["normalized_observed_logical_excitation"] = (
            excitation / divisor if excitation is not None else None
          )
        gauges[label] = plan
      records.append({
        "reference": path.as_posix(), "bits": record["bits"], "target": record["target"],
        "physical_qubits": len(unit.variables), "maximum_chain": record["maximum_chain"],
        "requested_maxQ": cap, **metrics, "gauge_flipped_variables": flipped, "gauges": gauges,
      })
  if not records:
    raise ValueError("no supported cap-64 embeddings")
  args.output.write_text(json.dumps({
    "schema": "cryptoqubo.dwave_chain_preflight.v1",
    "hardware": profile.__dict__, "sampling_submitted": False, "records": records,
  }, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
  main()

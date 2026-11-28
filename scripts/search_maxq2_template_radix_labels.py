#!/usr/bin/env python3
"""Transfer a fixed coefficient-two QUBO template to a new modulus.

Only the radix weights and their induced residue labels are searched.  The
QUBO coefficient graph is fixed, so feasibility depends only on its Boolean
zero support: every zero row must decode to a unit inverse pair, and every
unit inverse semantic must occur on at least one zero row.  The emitted leaf
has no auxiliary variables.

This is intentionally separate from the joint coefficient/radix MILP.  It is
both a transfer experiment and a much cheaper discriminator for whether a
coefficient graph is reusable across moduli.
"""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import dataclass
import itertools
import json
import math
from pathlib import Path
import sys
import time
from typing import Mapping, Sequence


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.generate_qubo_mod_maxq2_cache import collect_candidates
from scripts.search_joint_maxq2_radix import (
  atomic_json,
  qubo_feature_row,
  unit_residues,
  verify_leaf,
  word_bits,
)


DEFAULT_OUTPUT_DIR = (
  ROOT / "research_results" / "maxq2_tournament" / "template_label_lane"
)


def coefficient_count(width: int) -> int:
  return width * (width + 1) // 2 + 1


def split_coefficients(
    coefficients: Sequence[int], width: int,
) -> tuple[tuple[int, ...], dict[tuple[int, int], int], int]:
  values = tuple(map(int, coefficients))
  if len(values) != coefficient_count(width):
    raise ValueError(
      f"width {width} requires {coefficient_count(width)} coefficients, "
      f"not {len(values)}"
    )
  linear = values[:width]
  pairs: dict[tuple[int, int], int] = {}
  cursor = width
  for first in range(width):
    for second in range(first + 1, width):
      pairs[first, second] = values[cursor]
      cursor += 1
  return linear, pairs, values[-1]


def join_coefficients(
    linear: Sequence[int], pairs: Mapping[tuple[int, int], int], constant: int,
) -> tuple[int, ...]:
  width = len(linear)
  return (
    *map(int, linear),
    *(
      int(pairs.get((first, second), 0))
      for first in range(width)
      for second in range(first + 1, width)
    ),
    int(constant),
  )


def permute_coefficients(
    coefficients: Sequence[int], permutation: Sequence[int],
) -> tuple[int, ...]:
  """Rename variables, where new coordinate i is old coordinate perm[i]."""
  permutation = tuple(map(int, permutation))
  width = len(permutation)
  if sorted(permutation) != list(range(width)):
    raise ValueError("permutation must contain every variable exactly once")
  linear, pairs, constant = split_coefficients(coefficients, width)
  new_linear = tuple(linear[permutation[index]] for index in range(width))
  new_pairs = {
    (first, second): pairs[tuple(sorted((permutation[first], permutation[second])))]
    for first in range(width)
    for second in range(first + 1, width)
  }
  return join_coefficients(new_linear, new_pairs, constant)


def permute_basis(
    left: Sequence[int], right: Sequence[int], permutation: Sequence[int],
) -> tuple[tuple[int, ...], tuple[int, ...]]:
  joined = (*map(int, left), *map(int, right))
  renamed = tuple(joined[int(old)] for old in permutation)
  return renamed[:len(left)], renamed[len(left):]


def energy_support(
    coefficients: Sequence[int], left_width: int, right_width: int,
) -> tuple[tuple[tuple[int, int], ...], int, int]:
  """Return zero word-pairs, minimum energy, and maximum energy."""
  left_words = word_bits(left_width)
  right_words = word_bits(right_width)
  zeros: list[tuple[int, int]] = []
  minimum = 10**9
  maximum = -10**9
  for left_word, left_bits in enumerate(left_words):
    for right_word, right_bits in enumerate(right_words):
      features = qubo_feature_row((*left_bits, *right_bits))
      energy = sum(
        int(coefficient) * feature
        for coefficient, feature in zip(coefficients, features)
      )
      minimum = min(minimum, energy)
      maximum = max(maximum, energy)
      if energy == 0:
        zeros.append((left_word, right_word))
  return tuple(zeros), minimum, maximum


@dataclass
class LabelModel:
  model: object
  left_weights: tuple[object, ...]
  right_weights: tuple[object, ...]
  zero_edges: tuple[tuple[int, int], ...]
  units: tuple[int, ...]


def build_label_model(
    modulus: int,
    left_width: int,
    right_width: int,
    coefficients: Sequence[int],
    *,
    timeout: float,
    threads: int,
    seed: int,
    verbose: bool = False,
) -> LabelModel:
  """Build the exact fixed-template radix-label MILP."""
  import gurobipy as gp
  from gurobipy import GRB

  if modulus < 2:
    raise ValueError("modulus must be at least two")
  if any(math.gcd(residue, modulus) != 1 for residue in range(1, modulus)):
    raise ValueError("this transfer lane currently targets prime moduli")
  width = left_width + right_width
  coefficients = tuple(map(int, coefficients))
  if len(coefficients) != coefficient_count(width):
    raise ValueError("coefficient vector has the wrong width")
  if max(map(abs, coefficients), default=0) > 2:
    raise ValueError("fixed template exceeds max|Q|=2")
  zero_edges, minimum_energy, _maximum_energy = energy_support(
    coefficients, left_width, right_width
  )
  if minimum_energy < 0:
    raise ValueError("fixed template has a negative Boolean energy")
  if not zero_edges:
    raise ValueError("fixed template has no Boolean zero")

  units = unit_residues(modulus)
  if len(zero_edges) < len(units):
    raise ValueError("zero support is too small to cover every unit semantic")

  left_vertices = tuple(sorted({left for left, _right in zero_edges}))
  right_vertices = tuple(sorted({right for _left, right in zero_edges}))
  left_words = word_bits(left_width)
  right_words = word_bits(right_width)

  model = gp.Model("fixed_maxq2_template_radix_labels")
  model.Params.OutputFlag = int(verbose)
  model.Params.Presolve = 2
  model.Params.MIPFocus = 1
  model.Params.IntegralityFocus = 1
  model.Params.Symmetry = 2
  model.Params.Seed = seed
  model.Params.Threads = threads
  model.Params.TimeLimit = timeout

  left_weights = tuple(
    model.addVar(lb=1, ub=modulus - 1, vtype=GRB.INTEGER,
                 name=f"left_weight_{bit}")
    for bit in range(left_width)
  )
  right_weights = tuple(
    model.addVar(lb=1, ub=modulus - 1, vtype=GRB.INTEGER,
                 name=f"right_weight_{bit}")
    for bit in range(right_width)
  )
  # For a prime all nonzero weights are units.  Paired unit scaling therefore
  # makes this normalization WLOG, without imposing unsafe coordinate sorting.
  model.addConstr(left_weights[0] == 1, name="normalized_left_weight")

  left_label = model.addVars(
    left_vertices, units, vtype=GRB.BINARY, name="left_unit"
  )
  right_label = model.addVars(
    right_vertices, units, vtype=GRB.BINARY, name="right_unit"
  )
  left_carry = model.addVars(
    left_vertices, lb=0, ub=left_width, vtype=GRB.INTEGER, name="left_carry"
  )
  right_carry = model.addVars(
    right_vertices, lb=0, ub=right_width, vtype=GRB.INTEGER,
    name="right_carry"
  )
  for word in left_vertices:
    model.addConstr(
      gp.quicksum(left_label[word, unit] for unit in units) == 1,
      name=f"left_onehot_{word}",
    )
    model.addConstr(
      gp.quicksum(
        left_words[word][bit] * left_weights[bit]
        for bit in range(left_width)
      ) == gp.quicksum(
        unit * left_label[word, unit] for unit in units
      ) + modulus * left_carry[word],
      name=f"left_decode_{word}",
    )
  for word in right_vertices:
    model.addConstr(
      gp.quicksum(right_label[word, unit] for unit in units) == 1,
      name=f"right_onehot_{word}",
    )
    model.addConstr(
      gp.quicksum(
        right_words[word][bit] * right_weights[bit]
        for bit in range(right_width)
      ) == gp.quicksum(
        unit * right_label[word, unit] for unit in units
      ) + modulus * right_carry[word],
      name=f"right_decode_{word}",
    )

  # Every QUBO zero must be semantically valid.  Equality of the complete
  # one-hot vectors after inversion expresses this without edge-product vars.
  for edge, (left_word, right_word) in enumerate(zero_edges):
    for unit in units:
      model.addConstr(
        left_label[left_word, unit]
        == right_label[right_word, pow(unit, -1, modulus)],
        name=f"inverse_edge_{edge}_{unit}",
      )

  # Every semantic inverse pair must have at least one zero representative.
  for unit in units:
    model.addConstr(
      gp.quicksum(left_label[left_word, unit]
                  for left_word, _right_word in zero_edges) >= 1,
      name=f"semantic_coverage_{unit}",
    )

  model.setObjective(0.0, GRB.MINIMIZE)
  return LabelModel(
    model=model,
    left_weights=left_weights,
    right_weights=right_weights,
    zero_edges=zero_edges,
    units=units,
  )


def solve_template(
    modulus: int,
    left_width: int,
    right_width: int,
    coefficients: Sequence[int],
    *,
    timeout: float,
    threads: int,
    seed: int,
    verbose: bool = False,
    metadata: Mapping | None = None,
    extract_iis: bool = False,
) -> dict:
  started = time.monotonic()
  coefficients = tuple(map(int, coefficients))
  zero_edges, minimum_energy, _maximum_energy = energy_support(
    coefficients, left_width, right_width
  )
  units = unit_residues(modulus)
  base_payload = {
    "format": "cryptoqubo.fixed-maxq2-template-radix-labels.v1",
    "modulus": int(modulus),
    "target": 1,
    "left_width": int(left_width),
    "right_width": int(right_width),
    "total_variables": int(left_width + right_width),
    "auxiliary_bits": 0,
    "coefficient_bound": 2,
    "coefficients": list(coefficients),
    "zero_support_size": len(zero_edges),
    "required_semantic_count": len(units),
    "seed": int(seed),
    "threads": int(threads),
    "timeout_seconds": float(timeout),
    "left_basis": [],
    "right_basis": [],
    "verified": False,
    "template": dict(metadata or {}),
  }
  # A fixed QUBO has a fixed Boolean zero support.  Each zero can represent
  # only one semantic unit pair, hence this is an exact pigeonhole UNSAT
  # certificate before any radix-label optimization is needed.
  if len(zero_edges) < len(units):
    return {
      **base_payload,
      "solver_status": "exact_zero_support_cardinality_unsat",
      "status": "unsat",
      "elapsed_seconds": time.monotonic() - started,
      "node_count": 0.0,
      "solution_count": 0,
      "unsat_certificate": {
        "kind": "zero_support_cardinality",
        "available_zero_rows": len(zero_edges),
        "required_unit_semantics": len(units),
        "argument": (
          "Every semantic unit pair needs a distinct Boolean zero row, but "
          "the fixed coefficient template has fewer zero rows."
        ),
      },
    }
  if minimum_energy < 0:
    return {
      **base_payload,
      "solver_status": "exact_negative_energy_invalid",
      "status": "unsat",
      "elapsed_seconds": time.monotonic() - started,
      "node_count": 0.0,
      "solution_count": 0,
      "unsat_certificate": {
        "kind": "negative_boolean_energy",
        "minimum_energy": minimum_energy,
      },
    }

  from gurobipy import GRB

  built = build_label_model(
    modulus, left_width, right_width, coefficients,
    timeout=timeout, threads=threads, seed=seed, verbose=verbose,
  )
  model = built.model
  try:
    model.optimize()
    statuses = {
      GRB.OPTIMAL: "optimal",
      GRB.INFEASIBLE: "infeasible",
      GRB.TIME_LIMIT: "timeout",
      GRB.MEM_LIMIT: "memory_limit",
      GRB.INTERRUPTED: "interrupted",
      GRB.INF_OR_UNBD: "infeasible_or_unbounded",
    }
    solver_status = statuses.get(model.Status, f"gurobi_{model.Status}")
    payload = {
      **base_payload,
      "solver_status": solver_status,
      "status": "unknown",
      "elapsed_seconds": time.monotonic() - started,
      "node_count": float(model.NodeCount),
      "solution_count": int(model.SolCount),
    }
    if model.SolCount:
      left = tuple(int(round(variable.X)) for variable in built.left_weights)
      right = tuple(int(round(variable.X)) for variable in built.right_weights)
      verified, message, witnesses = verify_leaf(
        modulus, left, right, coefficients
      )
      if not verified:
        raise RuntimeError(f"fixed-template incumbent failed verification: {message}")
      payload.update({
        "status": "sat",
        "left_basis": list(left),
        "right_basis": list(right),
        "verified": True,
        "verification_message": message,
        "zero_witness_count": len(witnesses),
        "max_abs_coefficient": max(map(abs, coefficients), default=0),
        "nonzero_coefficients": sum(value != 0 for value in coefficients),
        "coefficient_l1": sum(map(abs, coefficients)),
      })
    elif model.Status == GRB.INFEASIBLE:
      payload["status"] = "unsat"
      if extract_iis:
        # An IIS without semantic-coverage constraints is monotone in the
        # zero-edge set: retaining its inverse edges preserves infeasibility,
        # while adding more zero edges can only add constraints.  If coverage
        # participates, extra zeros change the coverage expressions and the
        # subset is not a sound monotone conflict.
        model.computeIIS()
        names = tuple(
          constraint.ConstrName for constraint in model.getConstrs()
          if constraint.IISConstr
        )
        edge_indices = sorted({
          int(name.split("_")[2])
          for name in names if name.startswith("inverse_edge_")
        })
        left_vertices = sorted({
          int(name.rsplit("_", 1)[1]) for name in names
          if name.startswith(("left_onehot_", "left_decode_"))
        })
        right_vertices = sorted({
          int(name.rsplit("_", 1)[1]) for name in names
          if name.startswith(("right_onehot_", "right_decode_"))
        })
        has_coverage = any(
          name.startswith("semantic_coverage_") for name in names
        )
        core_edge_indices = set(edge_indices)
        # Vertex decode/one-hot constraints exist iff at least one zero edge
        # touches the vertex.  Choose a present incident edge as a sufficient
        # witness for recreating every IIS vertex in a future support.
        for vertex in left_vertices:
          incident = next(
            (index for index, edge in enumerate(built.zero_edges)
             if edge[0] == vertex), None,
          )
          if incident is not None:
            core_edge_indices.add(incident)
        for vertex in right_vertices:
          incident = next(
            (index for index, edge in enumerate(built.zero_edges)
             if edge[1] == vertex), None,
          )
          if incident is not None:
            core_edge_indices.add(incident)
        monotone_core = (
          [list(built.zero_edges[index]) for index in sorted(core_edge_indices)]
          if core_edge_indices and not has_coverage else []
        )
        payload["iis"] = {
          "constraint_count": len(names),
          "inverse_edge_count": len(edge_indices),
          "left_vertex_count": len(left_vertices),
          "right_vertex_count": len(right_vertices),
          "contains_semantic_coverage": has_coverage,
          "monotone_zero_edge_core": monotone_core,
          "constraint_names": list(names),
        }
    return payload
  finally:
    model.dispose()


def observed_templates(source_moduli: Sequence[int]) -> list[dict]:
  """Load verified, distinct 5+5 max-Q=2 coefficient templates."""
  grouped = collect_candidates()
  rows: list[dict] = []
  seen: set[tuple[int, ...]] = set()
  for modulus in source_moduli:
    for candidate in grouped.get(int(modulus), ()):
      if len(candidate["left_basis"]) != 5 or len(candidate["right_basis"]) != 5:
        continue
      coefficients = tuple(map(int, candidate["coefficients"]))
      if max(map(abs, coefficients), default=0) > 2 or coefficients in seen:
        continue
      verified, message, _witnesses = verify_leaf(
        int(modulus), candidate["left_basis"], candidate["right_basis"],
        coefficients,
      )
      if not verified:
        raise ValueError(f"bad source certificate {candidate['source']}: {message}")
      seen.add(coefficients)
      zeros, minimum, maximum = energy_support(coefficients, 5, 5)
      rows.append({
        "source_modulus": int(modulus),
        "source": str(candidate["source"]),
        "source_left_basis": list(map(int, candidate["left_basis"])),
        "source_right_basis": list(map(int, candidate["right_basis"])),
        "coefficients": list(coefficients),
        "zero_support_size": len(zeros),
        "minimum_energy": minimum,
        "maximum_energy": maximum,
        "nnz": sum(value != 0 for value in coefficients),
        "l1": sum(map(abs, coefficients)),
      })
  return rows


def diverse_templates(source_moduli: Sequence[int], limit: int) -> list[dict]:
  """Choose deterministic diversity by zero-support size, nnz, and L1."""
  rows = observed_templates(source_moduli)
  rows.sort(key=lambda row: (
    row["zero_support_size"], row["nnz"], row["l1"],
    row["source_modulus"], row["source"],
  ))
  if limit >= len(rows):
    return rows
  chosen: list[dict] = []
  remaining = list(rows)
  # Seed with each source modulus where possible.
  for modulus in source_moduli:
    match = next((row for row in remaining if row["source_modulus"] == modulus), None)
    if match is not None and len(chosen) < limit:
      chosen.append(match)
      remaining.remove(match)
  while remaining and len(chosen) < limit:
    def separation(row: Mapping) -> tuple:
      distance = min(
        abs(row["zero_support_size"] - old["zero_support_size"])
        + abs(row["nnz"] - old["nnz"])
        + abs(row["l1"] - old["l1"])
        for old in chosen
      ) if chosen else 0
      return (distance, -row["zero_support_size"], -row["nnz"], -row["l1"])
    selected = max(remaining, key=separation)
    chosen.append(selected)
    remaining.remove(selected)
  return chosen


def run_portfolio(
    target_modulus: int,
    *,
    source_moduli: Sequence[int],
    limit: int,
    timeout: float,
    threads: int,
    seed: int,
    output_dir: Path,
    verbose: bool = False,
) -> dict:
  templates = diverse_templates(source_moduli, limit)
  results: list[dict] = []
  output_dir = output_dir.resolve()
  output_dir.mkdir(parents=True, exist_ok=True)
  manifest_path = output_dir / f"p{target_modulus}_portfolio.json"
  for index, template in enumerate(templates):
    result = solve_template(
      target_modulus, 5, 5, template["coefficients"],
      timeout=timeout, threads=threads, seed=seed + index, verbose=verbose,
      metadata={key: value for key, value in template.items()
                if key != "coefficients"},
    )
    result_path = output_dir / (
      f"p{target_modulus}_template_{index:02d}_from_"
      f"p{template['source_modulus']}.json"
    )
    atomic_json(result_path, result)
    results.append({
      "path": result_path.relative_to(ROOT.resolve()).as_posix(),
      "source_modulus": template["source_modulus"],
      "source": template["source"],
      "zero_support_size": template["zero_support_size"],
      "nnz": template["nnz"],
      "l1": template["l1"],
      "status": result["status"],
      "solver_status": result["solver_status"],
      "verified": result["verified"],
      "elapsed_seconds": result["elapsed_seconds"],
      "node_count": result["node_count"],
    })
    atomic_json(manifest_path, {
      "format": "cryptoqubo.fixed-maxq2-template-portfolio.v1",
      "target_modulus": target_modulus,
      "source_moduli": list(map(int, source_moduli)),
      "requested_limit": limit,
      "completed": len(results),
      "timeout_seconds_per_template": timeout,
      "status_counts": dict(Counter(row["status"] for row in results)),
      "solver_status_counts": dict(Counter(
        row["solver_status"] for row in results
      )),
      "zero_support_distribution": {
        str(size): count for size, count in sorted(Counter(
          row["zero_support_size"] for row in results
        ).items())
      },
      "total_elapsed_seconds": sum(
        row["elapsed_seconds"] for row in results
      ),
      "total_node_count": sum(row["node_count"] for row in results),
      "results": results,
    })
    if result["status"] == "sat":
      break
  return json.loads(manifest_path.read_text(encoding="utf-8"))


def run_safe_permutation_control(
    source_modulus: int,
    *,
    timeout: float,
    threads: int,
    seed: int,
    output_dir: Path,
    verbose: bool = False,
) -> dict:
  """Recover a source leaf after renaming one coordinate on each side."""
  template = observed_templates([source_modulus])[0]
  permutation = (4, 1, 2, 3, 0, 9, 6, 7, 8, 5)
  coefficients = permute_coefficients(template["coefficients"], permutation)
  result = solve_template(
    source_modulus, 5, 5, coefficients,
    timeout=timeout, threads=threads, seed=seed, verbose=verbose,
    metadata={
      "control": "safe-coordinate-permutation-source-recovery",
      "source_modulus": source_modulus,
      "source": template["source"],
      "permutation_new_to_old": list(permutation),
    },
  )
  output_dir = output_dir.resolve()
  output_dir.mkdir(parents=True, exist_ok=True)
  atomic_json(
    output_dir / f"p{source_modulus}_safe_permutation_control.json", result
  )
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("target_modulus", type=int)
  parser.add_argument("--source-moduli", type=int, nargs="+", default=[17, 19])
  parser.add_argument("--limit", type=int, default=8)
  parser.add_argument("--timeout", type=float, default=90.0)
  parser.add_argument("--threads", type=int, default=2)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
  parser.add_argument("--safe-permutation-control", action="store_true")
  parser.add_argument("--verbose", action="store_true")
  args = parser.parse_args()
  if args.limit < 1 or args.timeout <= 0 or args.threads < 1:
    parser.error("limit, timeout, and threads must be positive")
  if args.safe_permutation_control:
    result = run_safe_permutation_control(
      args.target_modulus,
      timeout=args.timeout,
      threads=args.threads,
      seed=args.seed,
      output_dir=args.output_dir,
      verbose=args.verbose,
    )
    print(json.dumps({
      "status": result["status"],
      "solver_status": result["solver_status"],
      "verified": result["verified"],
      "elapsed_seconds": result["elapsed_seconds"],
    }))
    return
  manifest = run_portfolio(
    args.target_modulus,
    source_moduli=args.source_moduli,
    limit=args.limit,
    timeout=args.timeout,
    threads=args.threads,
    seed=args.seed,
    output_dir=args.output_dir,
    verbose=args.verbose,
  )
  print(json.dumps({
    "completed": manifest["completed"],
    "statuses": [row["status"] for row in manifest["results"]],
    "manifest": str(args.output_dir / f"p{args.target_modulus}_portfolio.json"),
  }))


if __name__ == "__main__":
  main()

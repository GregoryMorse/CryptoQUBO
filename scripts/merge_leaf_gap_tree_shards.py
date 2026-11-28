#!/usr/bin/env python3
"""Merge completed append-gap tree shards without discarding chart ancestry."""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path


def atomic_json(path: Path, payload) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def side_swap_radix_key(node: dict):
  left = tuple(map(int, node["left_basis"]))
  right = tuple(map(int, node["right_basis"]))
  pair = min((left, right), (right, left))
  return int(node["modulus"]), pair


def node_score(node: dict):
  coefficients = tuple(map(int, node["coefficients"]))
  return (
    len(node["left_basis"]) + len(node["right_basis"]),
    max(map(abs, coefficients), default=0),
    sum(value != 0 for value in coefficients),
    sum(map(abs, coefficients)),
    node["id"],
  )


def merge_payloads(
  payloads: list[dict], *, allow_running_snapshots: bool = False
) -> dict:
  nodes = {}
  edges = []
  input_statuses = []
  for shard_index, payload in enumerate(payloads):
    status = payload.get("status")
    input_statuses.append(status)
    if status != "complete" and not (
      allow_running_snapshots and status == "running"
    ):
      raise ValueError(f"shard {shard_index} is not complete")
    for node in payload["nodes"]:
      current = nodes.get(node["id"])
      if current is None or node_score(node) < node_score(current):
        # The identity fixes modulus, radices, selected chart, and ancestry.
        # Independent runs may attach differently conditioned coefficients or
        # artifact paths to that same chart; retain the lexicographically
        # better verified certificate.
        nodes[node["id"]] = node
    for edge in payload["edges"]:
      edges.append({"shard": shard_index, **edge})

  def requested_maximum(payload: dict) -> int:
    scope = payload.get("scope") or {}
    if "maximum_modulus" in scope:
      return int(scope["maximum_modulus"])
    # Running checkpoints intentionally contain only completed observations.
    # Their merge range is therefore observational, not a claim about the
    # unfinished requested range.
    return max(
      (int(node["modulus"]) for node in payload.get("nodes", [])),
      default=1,
    )

  maximum = max(map(requested_maximum, payloads))
  rows = []
  for modulus in range(2, maximum + 1):
    candidates = [node for node in nodes.values() if node["modulus"] == modulus]
    if not candidates:
      rows.append({"modulus": modulus, "status": "missing"})
      continue
    best = min(candidates, key=node_score)
    score = node_score(best)
    q2_candidates = [
      node for node in candidates
      if max(map(abs, node["coefficients"]), default=0) <= 2
    ]
    best_q2 = min(q2_candidates, key=node_score) if q2_candidates else None
    orbits = {side_swap_radix_key(node) for node in candidates}
    rows.append({
      "modulus": modulus, "status": "sat", "best_node": best["id"],
      "depth": best["depth"], "variables": score[0],
      "max_abs_coefficient": score[1], "nonzero": score[2], "l1": score[3],
      "left_basis": best["left_basis"], "right_basis": best["right_basis"],
      "best_is_q2": score[1] <= 2,
      "q2_exists": best_q2 is not None,
      "q2_candidate_count": len(q2_candidates),
      "q2_variables": (
        len(best_q2["left_basis"]) + len(best_q2["right_basis"])
        if best_q2 else None
      ),
      "q2_left_basis": best_q2["left_basis"] if best_q2 else None,
      "q2_right_basis": best_q2["right_basis"] if best_q2 else None,
      "candidate_count": len(candidates),
      "radix_pair_orbits_up_to_side_swap": len(orbits),
    })
  return {
    "format": "cryptoqubo.append-gap-leaf-tree-merged.v1",
    "status": (
      "complete" if all(status == "complete" for status in input_statuses)
      else "observed_snapshot"
    ),
    "input_statuses": input_statuses,
    "shard_count": len(payloads),
    "node_count": len(nodes), "edge_count": len(edges),
    "edge_status_counts": dict(sorted(Counter(
      edge["status"] for edge in edges
    ).items())),
    "covered_moduli": sum(row["status"] == "sat" for row in rows),
    "q2_moduli": [row["modulus"] for row in rows if row.get("q2_exists")],
    "moduli": rows, "nodes": list(nodes.values()), "edges": edges,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("shard", nargs="+", type=Path)
  parser.add_argument("--output-dir", type=Path, required=True)
  parser.add_argument(
    "--allow-running-snapshots", action="store_true",
    help=(
      "merge exact positive nodes from tree.partial.json inputs; the output "
      "is labelled observed_snapshot rather than complete"
    ),
  )
  args = parser.parse_args()
  payloads = []
  for path in args.shard:
    if path.is_dir():
      path = path / "tree.json"
    payloads.append(json.loads(path.read_text(encoding="utf-8")))
  merged = merge_payloads(
    payloads, allow_running_snapshots=args.allow_running_snapshots
  )
  args.output_dir.mkdir(parents=True, exist_ok=True)
  atomic_json(args.output_dir / "tree.json", merged)
  lines = [
    f"# merged append-gap leaf tree ({merged['status']})",
    "# n status depth vars maxQ best-is-q2 q2-exists q2vars q2charts charts radix-orbits L R Q2L Q2R",
  ]
  for row in merged["moduli"]:
    if row["status"] != "sat":
      lines.append(f"n={row['modulus']} missing")
      continue
    lines.append(
      f"n={row['modulus']} sat depth={row['depth']} vars={row['variables']} "
      f"maxQ={row['max_abs_coefficient']} "
      f"best-is-q2={str(row['best_is_q2']).lower()} "
      f"q2-exists={str(row['q2_exists']).lower()} q2vars={row['q2_variables']} "
      f"q2charts={row['q2_candidate_count']} charts={row['candidate_count']} "
      f"radix-orbits={row['radix_pair_orbits_up_to_side_swap']} "
      f"L={tuple(row['left_basis'])} R={tuple(row['right_basis'])} "
      f"Q2L={tuple(row['q2_left_basis']) if row['q2_left_basis'] else None} "
      f"Q2R={tuple(row['q2_right_basis']) if row['q2_right_basis'] else None}"
    )
  (args.output_dir / "tree.txt").write_text(
    "\n".join(lines) + "\n", encoding="utf-8"
  )
  print(json.dumps({
    key: merged[key] for key in (
      "status", "shard_count", "node_count", "edge_count",
      "edge_status_counts", "covered_moduli", "q2_moduli",
    )
  }, indent=2))


if __name__ == "__main__":
  main()

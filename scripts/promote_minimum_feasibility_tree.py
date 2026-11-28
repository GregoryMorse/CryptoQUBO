#!/usr/bin/env python3
"""Verify and score-promote target-one leaves from a feasibility DAG."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import (
  DEFAULT_MODULAR_CACHE,
  load_modular_cache,
  save_modular_cache,
)
from scripts.generate_qubo_mod_cache import (
  cache_entry_score,
  load_fixed_search_certificate,
)


def node_payload(node: dict) -> dict:
  return {
    "status": "sat",
    "relation": "fixed_product",
    "modulus": int(node["modulus"]),
    "target": 1,
    "left_basis": list(map(int, node["left_basis"])),
    "right_basis": list(map(int, node["right_basis"])),
    "auxiliary_bits": int(node.get("auxiliary_bits", 0)),
    "coefficients": list(map(int, node["coefficients"])),
  }


def node_score(node: dict) -> tuple:
  coefficients = tuple(map(int, node["coefficients"]))
  left = tuple(map(int, node["left_basis"]))
  right = tuple(map(int, node["right_basis"]))
  auxiliaries = int(node.get("auxiliary_bits", 0))
  return (
    len(left) + len(right) + auxiliaries,
    auxiliaries,
    max(map(abs, coefficients), default=0),
    int(tuple(sorted(left)) != tuple(sorted(right))),
    sum(value != 0 for value in coefficients),
    sum(map(abs, coefficients)),
    max(len(left), len(right)),
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("tree", type=Path)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--maximum-modulus", type=int, default=128)
  args = parser.parse_args()

  source = json.loads(args.tree.read_text(encoding="utf-8"))
  entries = load_modular_cache(args.cache)
  accepted = []
  verified = 0
  for node in source.get("nodes", ()):
    modulus = int(node["modulus"])
    if modulus > args.maximum_modulus:
      continue
    key = (modulus, 1, False)
    current = entries.get(key)
    # Exhaustive verification is exponential in the exposed width.  Tree
    # nodes were verified when created, but promotion deliberately verifies
    # again; avoid paying that cost for a candidate whose metadata proves it
    # cannot beat the current lexicographic catalog score.
    if current is not None and cache_entry_score(current) <= node_score(node):
      continue
    additions = load_fixed_search_certificate(node_payload(node))
    candidate = additions.get((modulus, 1, False))
    if candidate is None:
      continue
    verified += 1
    if current is not None and cache_entry_score(current) <= cache_entry_score(candidate):
      continue
    before = None if current is None else cache_entry_score(current)[:7]
    entries[key] = candidate
    accepted.append({
      "modulus": modulus,
      "before": before,
      "after": cache_entry_score(candidate)[:7],
      "node": node.get("id"),
    })
  save_modular_cache(args.cache, entries)
  print(json.dumps({
    "tree": str(args.tree),
    "cache": str(args.cache),
    "verified_nodes": verified,
    "promoted_count": len(accepted),
    "promoted": accepted,
  }, indent=2))


if __name__ == "__main__":
  main()

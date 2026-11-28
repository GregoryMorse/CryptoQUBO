#!/usr/bin/env python3
"""Split active modular catalogs into atomic leaves and derived composites.

Primes and prime powers are the atomic CRT leaves.  A modulus with at least
two distinct prime factors is reconstructed exactly, on demand, by summing
the QUBOs of its pairwise-coprime prime-power factors.  This migration is
reversible: it copies every pre-migration artifact and also writes compact
composite-only cache files under ``research_results`` before changing active
data.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import shutil
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import (
  atomic_prime_power_entries,
  compose_crt_cache_entry,
  is_prime_power_modulus,
  load_modular_cache,
  modular_cache_payload,
  save_modular_cache,
)
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  ExistentialModularSquareProblem,
  verify_existential_modular_multiplication_qubo,
)
from scripts.generate_modular_feasibility_tree import summary as tree_summary
from scripts.generate_qubo_mod_maxq2_cache import (
  production_prime_power_frontier,
  render_text as maxq2_text,
)


DATA = ROOT / "sat_qubo" / "data"
DEFAULT_ARCHIVE = (
  ROOT / "research_results" / "composite_modular_qubo_archive"
)
CACHE_NAMES = (
  "qubo_mod_n_eq_k.json",
  "qubo_mod_n_eq_k_compact_bounded.json",
  "qubo_mod_n_eq_k_maxQ2.json",
  "qubo_mod_n_eq_k_maxQ2_aux.json",
)
TREE_NAMES = (
  "qubo_mod_n_eq_k_feasibility_tree.json",
  "qubo_mod_n_eq_k_maxQ2_feasibility_tree.json",
)


def atomic_write(path: Path, contents: str) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(contents, encoding="utf-8", newline="\n")
  temporary.replace(path)


def archive_original(path: Path, archive: Path) -> None:
  archive.mkdir(parents=True, exist_ok=True)
  destination = archive / f"{path.stem}.full{path.suffix}"
  if not destination.exists():
    shutil.copy2(path, destination)
  text = path.with_suffix(".txt")
  archived_text = archive / f"{path.stem}.full.txt"
  if text.exists() and not archived_text.exists():
    shutil.copy2(text, archived_text)


def verify_composite_derivations(entries: dict) -> dict:
  atomic = atomic_prime_power_entries(entries)
  derived = {
    key: entry for key, entry in entries.items()
    if not is_prime_power_modulus(int(key[0]))
  }
  started = time.perf_counter()
  verified = 0
  for modulus, target, square in sorted(derived):
    entry = compose_crt_cache_entry(
      atomic, modulus, target=target, square=square,
    )
    if square:
      problem = ExistentialModularSquareProblem(
        modulus, tuple(entry[2]), tuple(entry[4]),
      )
    else:
      problem = ExistentialModularMultiplicationProblem(
        modulus, target, tuple(entry[2]), tuple(entry[3]),
        _coverage_proved=True,
      )
    valid, message, _witnesses = (
      verify_existential_modular_multiplication_qubo(
        problem, entry[6], len(entry[7]),
      )
    )
    if not valid:
      raise ValueError(
        f"CRT reconstruction failed for {(modulus, target, square)}: "
        f"{message}"
      )
    verified += 1
  return {
    "derived_entries": len(derived),
    "exhaustively_verified_reconstructions": verified,
    "verification_seconds": time.perf_counter() - started,
  }


def filter_maxq2_payload(
  path: Path, atomic: dict, *, source_path: Path | None = None,
) -> None:
  payload = json.loads(
    (source_path or path).read_text(encoding="utf-8")
  )
  records = [
    record for record in payload.get("entries", ())
    if is_prime_power_modulus(int(record["modulus"]))
  ]
  payload["entries"] = records
  payload["description"] = (
    "Best verified zero-auxiliary max-absolute-coefficient-at-most-two "
    "atomic QUBO certificates for xy=1 modulo prime powers."
  )
  scope = dict(payload.get("scope", {}))
  scope["moduli"] = "primes and prime powers; composites are CRT-derived"
  scope["derived_composite_policy"] = (
    "solver-free CRT composition from pairwise-coprime prime-power leaves"
  )
  payload["scope"] = scope
  ledger = dict(payload.get("coverage_ledger", {}))
  covered = sorted(key[0] for key in atomic)
  ledger["covered_moduli"] = covered
  if "production_prime_power_k1_relations" in ledger:
    ledger["missing_moduli"] = sorted(
      set(ledger["production_prime_power_k1_relations"]) - set(covered)
    )
  payload["coverage_ledger"] = ledger
  atomic_write(path, json.dumps(payload, indent=2) + "\n")
  provenance = {
    (
      int(record["modulus"]), int(record["target"]),
      record.get("relation") == "square",
    ):
    str(record.get("source", "archived-active-catalog"))
    for record in records
  }
  frontier = production_prime_power_frontier(DATA / "qubo_mod_n_eq_k.json")
  atomic_write(path.with_suffix(".txt"), maxq2_text(
    atomic, provenance, frontier,
  ))


def filter_tree(
  path: Path, *, source_path: Path | None = None,
) -> tuple[int, int]:
  payload = json.loads(
    (source_path or path).read_text(encoding="utf-8")
  )
  before = len(payload.get("nodes", ()))
  nodes = [
    node for node in payload.get("nodes", ())
    if is_prime_power_modulus(int(node["modulus"]))
  ]
  node_ids = {node["id"] for node in nodes}
  for node in nodes:
    if node.get("parent") not in node_ids:
      node["parent"] = None
  edges = [
    edge for edge in payload.get("edges", ())
    if edge.get("parent") in node_ids and edge.get("child") in node_ids
  ]
  rows = [
    row for row in payload.get("moduli", ())
    if is_prime_power_modulus(int(row["modulus"]))
  ]
  payload["nodes"], payload["edges"], payload["moduli"] = nodes, edges, rows
  payload["node_count"], payload["edge_count"] = len(nodes), len(edges)
  payload["description"] = (
    str(payload.get("description", "")) + " Active view contains only atomic "
    "prime and prime-power leaves; composite nodes are archived and derived "
    "by exact CRT composition."
  ).strip()
  scope = dict(payload.get("scope", {}))
  scope["moduli"] = "primes and prime powers"
  scope["atomic_prime_power_only"] = True
  scope["derived_composite_policy"] = (
    "solver-free CRT composition from pairwise-coprime prime-power leaves"
  )
  payload["scope"] = scope
  atomic_write(path, json.dumps(payload, indent=2) + "\n")
  atomic_write(path.with_suffix(".txt"), tree_summary(payload))
  return before, len(nodes)


def migrate(archive: Path = DEFAULT_ARCHIVE, *, verify: bool = True) -> dict:
  archive.mkdir(parents=True, exist_ok=True)
  manifest = {
    "format": "cryptoqubo.composite-modular-qubo-archive",
    "version": 1,
    "policy": (
      "Active catalogs retain only primes and prime powers. Moduli with two "
      "or more distinct prime factors are exact solver-free CRT derivatives."
    ),
    "catalogs": {},
    "trees": {},
  }
  for name in CACHE_NAMES:
    path = DATA / name
    archive_original(path, archive)
    original = archive / f"{path.stem}.full{path.suffix}"
    entries = load_modular_cache(original)
    atomic = atomic_prime_power_entries(entries)
    composites = {key: entry for key, entry in entries.items() if key not in atomic}
    if composites:
      save_modular_cache(archive / f"{path.stem}.composites.json", composites)
    if name == "qubo_mod_n_eq_k.json" and verify:
      manifest["derivation_audit"] = verify_composite_derivations(entries)
    if name == "qubo_mod_n_eq_k_maxQ2.json":
      filter_maxq2_payload(path, atomic, source_path=original)
    else:
      save_modular_cache(path, atomic)
    manifest["catalogs"][name] = {
      "before": len(entries),
      "atomic_after": len(atomic),
      "archived_composites": len(composites),
      "composite_moduli": sorted({key[0] for key in composites}),
    }
  for name in TREE_NAMES:
    path = DATA / name
    archive_original(path, archive)
    original = archive / f"{path.stem}.full{path.suffix}"
    before, after = filter_tree(path, source_path=original)
    manifest["trees"][name] = {
      "nodes_before": before,
      "atomic_nodes_after": after,
      "archived_nodes": before - after,
    }
  atomic_write(
    archive / "manifest.json", json.dumps(manifest, indent=2) + "\n",
  )
  lines = [
    "# Composite modular-QUBO archive",
    "# Active catalogs contain primes and prime powers only.",
    "# Composite relations are reconstructed by exact solver-free CRT.",
  ]
  for name, row in manifest["catalogs"].items():
    lines.append(
      f"{name}: before={row['before']} atomic={row['atomic_after']} "
      f"archived-composites={row['archived_composites']}"
    )
  atomic_write(archive / "README.txt", "\n".join(lines) + "\n")
  return manifest


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--archive", type=Path, default=DEFAULT_ARCHIVE)
  parser.add_argument("--skip-exhaustive-verification", action="store_true")
  args = parser.parse_args()
  print(json.dumps(migrate(
    args.archive, verify=not args.skip_exhaustive_verification,
  ), indent=2))


if __name__ == "__main__":
  main()

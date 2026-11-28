#!/usr/bin/env python3
"""Verify in parallel and score-promote CRT-composed product leaves."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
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
from scripts.promote_polished_modular_certificates import prospective_score


def _verify(payload: dict):
  modulus = int(payload["modulus"])
  additions = load_fixed_search_certificate(payload)
  return modulus, additions.get((modulus, 1, False))


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("source", type=Path)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--minimum", type=int, default=2)
  parser.add_argument("--maximum", type=int, default=128)
  parser.add_argument("--workers", type=int, default=1)
  args = parser.parse_args()
  source = json.loads(args.source.read_text(encoding="utf-8"))
  entries = load_modular_cache(args.cache)
  candidates = []
  skipped = []
  for payload in source.get("records", ()):
    modulus = int(payload["modulus"])
    if not args.minimum <= modulus <= args.maximum:
      continue
    key = (modulus, 1, False)
    current = entries.get(key)
    if current is not None and prospective_score(payload) >= cache_entry_score(current):
      skipped.append(modulus)
      continue
    candidates.append(payload)
  if args.workers > 1:
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
      verified = list(executor.map(_verify, candidates))
  else:
    verified = [_verify(payload) for payload in candidates]
  promoted = []
  for modulus, candidate in verified:
    if candidate is None:
      raise AssertionError(f"CRT certificate n={modulus} did not verify")
    key = (modulus, 1, False)
    current = entries.get(key)
    if current is not None and cache_entry_score(current) <= cache_entry_score(candidate):
      continue
    entries[key] = candidate
    promoted.append({
      "modulus": modulus,
      "before": None if current is None else cache_entry_score(current)[:7],
      "after": cache_entry_score(candidate)[:7],
    })
  save_modular_cache(args.cache, entries)
  print(json.dumps({
    "verified_candidates": len(verified),
    "skipped_non_improving": len(skipped),
    "promoted_count": len(promoted),
    "promoted": promoted,
  }, indent=2))


if __name__ == "__main__":
  main()

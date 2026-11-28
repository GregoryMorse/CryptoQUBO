#!/usr/bin/env python3
"""Import exact quotient/state leaves when they improve the modular cache."""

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
  modular_leaf_cache_entry,
  save_modular_cache,
)


def _rank(entry: tuple) -> tuple[int, int, int, int]:
  variables = int(entry[0]) + int(entry[1]) + len(entry[7])
  coefficients = tuple(map(int, entry[6]))
  return (
    variables,
    len(entry[7]),
    max(map(abs, coefficients), default=0),
    sum(value != 0 for value in coefficients),
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("certificates", type=Path, nargs="+")
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument(
    "--apply", action="store_true",
    help="write improvements; the default performs a verified dry run",
  )
  args = parser.parse_args()
  entries = load_modular_cache(args.cache)
  changed = False
  for path in args.certificates:
    payload = json.loads(path.read_text(encoding="utf-8"))
    key, candidate = modular_leaf_cache_entry(payload)
    previous = entries.get(key)
    candidate_rank = _rank(candidate)
    previous_rank = None if previous is None else _rank(previous)
    accepted = previous is None or candidate_rank < previous_rank
    print(
      f"{path}: key={key} candidate={candidate_rank} "
      f"previous={previous_rank} accepted={accepted}"
    )
    if accepted:
      entries[key] = candidate
      changed = True
  if args.apply and changed:
    save_modular_cache(args.cache, entries)


if __name__ == "__main__":
  main()

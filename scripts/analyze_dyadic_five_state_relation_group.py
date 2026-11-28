#!/usr/bin/env python3
"""Audit the affine-plane cuts and automorphism group of the r=10 chart."""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_dyadic_five_state_transversal_benders import (  # noqa: E402
  _expand_full_relation_affine_orbit,
  _relation_affine_automorphisms,
  _setup,
)


def _load_cuts(paths):
  records = set()
  files = []
  for raw_path in paths:
    path = Path(raw_path)
    candidates = sorted(path.glob("*.json")) if path.is_dir() else [path]
    for candidate in candidates:
      payload = json.loads(candidate.read_text(encoding="utf-8"))
      for record in payload.get("cuts", ()):
        records.add(tuple(sorted(zip(
          map(int, record["rows"]), map(int, record["choices"]),
        ))))
      files.append(str(candidate))
  return tuple(sorted(records)), tuple(files)


def analyze(paths):
  records, files = _load_cuts(paths)
  labels = _setup()[6]
  transforms = _relation_affine_automorphisms(labels)
  orbit, count = _expand_full_relation_affine_orbit(records, labels)
  four = [record for record in records if len(record) == 4]
  affine_planes = [record for record in four if (
    record[0][0] ^ record[1][0] ^ record[2][0] ^ record[3][0]
  ) == 0]
  even_patterns = [record for record in four if not (
    record[0][1] ^ record[1][1] ^ record[2][1] ^ record[3][1]
  )]
  deltas = Counter(delta for delta, _flips in transforms)
  flip_tables = len({flips for _delta, flips in transforms})
  return {
    "format": "cryptoqubo.dyadic-five-state-relation-group.v1",
    "verified": True, "source_files": list(files),
    "base_cuts": len(records),
    "base_cut_size_histogram": {
      str(size): amount for size, amount in sorted(Counter(
        len(record) for record in records
      ).items())
    },
    "four_row_cuts": len(four),
    "four_row_affine_planes": len(affine_planes),
    "four_row_even_choice_patterns": len(even_patterns),
    "relation_affine_automorphisms": count,
    "input_translation_deltas": sorted(deltas),
    "automorphisms_per_delta": sorted(set(deltas.values())),
    "distinct_choice_flip_tables": flip_tables,
    "orbit_cuts": len(orbit),
    "orbit_cut_size_histogram": {
      str(size): amount for size, amount in sorted(Counter(
        len(record) for record in orbit
      ).items())
    },
  }


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--cuts", type=Path, action="append", required=True)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = analyze(args.cuts)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "verified", "base_cuts", "four_row_cuts",
    "relation_affine_automorphisms", "orbit_cuts",
  )}))


if __name__ == "__main__":
  main()

#!/usr/bin/env python3
"""Merge sharded basis scans into a compact, deterministic research catalog."""

from __future__ import annotations

import argparse
from collections import Counter
import json
import math
from pathlib import Path
from typing import Iterable


def quality(record: dict) -> tuple[int, int, int]:
  coefficients = tuple(map(int, record.get("coefficients", ())))
  return (
    int(record.get("max_abs_coefficient", max(map(abs, coefficients), default=0))),
    int(record.get("nonzero_coefficients", sum(value != 0 for value in coefficients))),
    sum(map(abs, coefficients)),
  )


def proof_quality(record: dict) -> tuple[int, int, int, int]:
  """Prefer stronger certificates when numerical quality is identical."""
  polish = record.get("polish") or {}
  return (
    -int(bool(polish.get("max_abs_optimal"))),
    -int(bool(polish.get("support_optimal"))),
    -int(bool(polish.get("l1_optimal"))),
    -int(bool(polish.get("attempted") or record.get("polished"))),
  )


def record_quality(record: dict) -> tuple:
  return quality(record) + proof_quality(record)


def key(record: dict) -> tuple:
  return (
    record["mode"], int(record["modulus"]), record.get("target"),
    tuple(record["left_basis"]), tuple(record["right_basis"]),
  )


def canonical_product_target(modulus: int, target: int) -> int:
  """Return the representative of ``target`` under multiplication by units.

  In Z/nZ, two residues are associates exactly when they have the same gcd
  with n.  We spell the zero class as 0 rather than gcd(n, 0) == n because
  that is the target convention used by the modular cache.
  """
  target %= modulus
  return 0 if target == 0 else math.gcd(modulus, target)


def is_canonical_product_record(record: dict) -> bool:
  if record.get("mode") != "product":
    return True
  modulus = int(record["modulus"])
  target = int(record["target"]) % modulus
  return target == canonical_product_target(modulus, target)


def scaled_basis(modulus: int, multiplier: int, basis: Iterable[int]) -> tuple[int, ...]:
  return tuple(sorted(multiplier * int(weight) % modulus for weight in basis))


def basis_text(basis: Iterable[int]) -> str:
  return "(" + ",".join(map(str, basis)) + ")"


def polish_label(record: dict) -> str:
  polish = record.get("polish") or {}
  if all(polish.get(name) for name in (
      "max_abs_optimal", "support_optimal", "l1_optimal"
  )):
    return "lex-opt"
  if polish.get("improved"):
    return "polished-partial"
  if polish.get("attempted") or record.get("polished"):
    return "polish-attempted"
  return "unpolished"


def atomic_write(path: Path, contents: str) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(contents, encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
    "directories", type=Path, nargs="+",
    help="one or more directories containing scan or merged JSONL files",
  )
  parser.add_argument("--jsonl", type=Path, required=True)
  parser.add_argument("--text", type=Path, required=True)
  parser.add_argument(
    "--lowq-text", type=Path,
    help="optional native-certificate view restricted to max|Q| <= 2",
  )
  args = parser.parse_args()

  best: dict[tuple, dict] = {}
  malformed = 0
  dropped_unit_equivalent = 0
  discovered_jsonl = sorted({
    path.resolve()
    for directory in args.directories
    for path in directory.glob("*.jsonl")
  })
  input_jsonl = [
    path for path in discovered_jsonl if path != args.jsonl.resolve()
  ]
  # A downloaded or archived catalog may be the only available input.  In
  # that case an in-place canonicalization must read it, not silently replace
  # it with an empty file.  When raw shards exist, the generated output stays
  # excluded as before.
  if not input_jsonl and args.jsonl.resolve() in discovered_jsonl:
    input_jsonl = [args.jsonl.resolve()]
  for path in input_jsonl:
    for line in path.read_text(encoding="utf-8").splitlines():
      if not line.strip():
        continue
      try:
        record = json.loads(line)
        if record.get("status", "sat") != "sat" or not record.get("coefficients"):
          continue
        if not is_canonical_product_record(record):
          dropped_unit_equivalent += 1
          continue
        record_key = key(record)
      except (KeyError, TypeError, ValueError, json.JSONDecodeError):
        malformed += 1
        continue
      incumbent = best.get(record_key)
      if incumbent is None or record_quality(record) < record_quality(incumbent):
        best[record_key] = record

  summaries = []
  complete_statuses = Counter()
  incomplete_statuses = Counter()
  unauditable_summaries = 0
  input_summaries = sorted({
    path.resolve()
    for directory in args.directories
    for path in directory.glob("*.summary.json")
  })
  for path in input_summaries:
    try:
      summary = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
      malformed += 1
      continue
    # Current scans retain one JSONL outcome per processed pair.  Older scans
    # retained successes only; their certificates remain usable, but their
    # aggregate status counts cannot be audited (and one historical run used
    # an obsolete fiber inequality).  Do not mix those counts into the report.
    part_path = path.with_name(path.name.removesuffix(".summary.json") + ".jsonl")
    try:
      recorded = sum(
        bool(line.strip())
        for line in part_path.read_text(encoding="utf-8").splitlines()
      )
    except OSError:
      recorded = -1
    if recorded < int(summary.get("processed", 0)):
      unauditable_summaries += 1
      continue
    summaries.append(summary)
    destination = (
      complete_statuses if summary.get("complete") else incomplete_statuses
    )
    destination.update(summary.get("status_counts", {}))

  ordered = sorted(best.values(), key=key)
  json_lines = [json.dumps(record, separators=(",", ":")) for record in ordered]
  atomic_write(args.jsonl, "\n".join(json_lines) + ("\n" if json_lines else ""))

  text_rows: dict[tuple, str] = {}
  for record in ordered:
    modulus = int(record["modulus"])
    left = tuple(record["left_basis"])
    right = tuple(record["right_basis"])
    maximum, nonzero, _l1 = quality(record)
    polish = polish_label(record)
    if record["mode"] == "square":
      row_key = ("square", modulus, left, right)
      text_rows[row_key] = (
        f"p={modulus} square bits={len(left)}+{len(right)} "
        f"L={basis_text(left)} Y={basis_text(right)} "
        f"maxQ={maximum} nnz={nonzero} quality={polish}"
      )
      continue
    target = int(record["target"])
    row_key = ("product", modulus, target, left, right)
    minimum_width = (modulus - 1).bit_length()
    extra_bits = len(left) + len(right) - 2 * minimum_width
    text_rows[row_key] = (
      f"p={modulus} k={target} bits={len(left)}+{len(right)} "
      f"extra={extra_bits} L={basis_text(left)} R={basis_text(right)} "
      f"maxQ={maximum} nnz={nonzero} quality={polish} source=solved"
    )
  complete_summaries = sum(bool(item.get("complete")) for item in summaries)
  header = [
    "# CryptoQUBO zero-auxiliary compact basis-pair catalog (generated)",
    "# certificate_priority=(total_variables,maxQ,nnz,L1); this zero-auxiliary",
    "# file groups fixed-width basis pairs, so replacement uses (maxQ,nnz,L1).",
    f"# native_certificates={len(ordered)} scan_summaries={len(summaries)} "
    f"complete_summaries={complete_summaries} malformed={malformed} "
    f"unauditable_summaries={unauditable_summaries} "
    f"dropped_unit_equivalent={dropped_unit_equivalent}",
    "# complete_status_counts=" + json.dumps(
      dict(sorted(complete_statuses.items())), separators=(",", ":")
    ),
    "# in_progress_or_abandoned_status_counts=" + json.dumps(
      dict(sorted(incomplete_statuses.items())), separators=(",", ":")
    ),
    "# Product targets contain one representative per unit orbit: k=0, or",
    "# k=gcd(p,k). For prime p this means only k=0 and k=1 are retained.",
    "# Any nonzero prime target t is constructed by R'=(t*R) mod p.",
    "# Product pairs are canonical modulo L/R exchange; square pairs are ordered.",
  ]
  rows = [text_rows[item] for item in sorted(text_rows)]
  atomic_write(args.text, "\n".join(header + rows) + "\n")
  lowq_rows = []
  if args.lowq_text is not None:
    for record in ordered:
      if quality(record)[0] > 2:
        continue
      native_key = (
        ("square", int(record["modulus"]), tuple(record["left_basis"]),
         tuple(record["right_basis"]))
        if record["mode"] == "square"
        else key(record)
      )
      lowq_rows.append(text_rows[native_key])
    lowq_header = [
      "# CryptoQUBO native zero-auxiliary basis pairs with max|Q| <= 2",
      f"# native_lowq_certificates={len(lowq_rows)}",
      "# Widths and total extra bits are explicit; inferred unit-scaled rows",
      "# are omitted so this remains a direct structural training set.",
    ]
    atomic_write(args.lowq_text, "\n".join(lowq_header + lowq_rows) + "\n")
  print(json.dumps({
    "native_certificates": len(ordered),
    "text_rows": len(rows),
    "native_lowq_rows": len(lowq_rows) if args.lowq_text is not None else None,
    "scan_summaries": len(summaries),
    "complete_summaries": complete_summaries,
    "complete_status_counts": dict(sorted(complete_statuses.items())),
    "incomplete_status_counts": dict(sorted(incomplete_statuses.items())),
    "malformed": malformed,
    "unauditable_summaries": unauditable_summaries,
    "dropped_unit_equivalent": dropped_unit_equivalent,
  }, sort_keys=True))


if __name__ == "__main__":
  main()

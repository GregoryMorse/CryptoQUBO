#!/usr/bin/env python3
"""Generate compact best-certificate views for quotient/state CRT leaves."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path


def _state_witness_fingerprint(payload: dict) -> str | None:
  witnesses = payload.get("color_witnesses")
  if not witnesses:
    return None
  rows = sorted(
    (int(left), int(right), int(state))
    for left, right, state in witnesses
  )
  canonical = json.dumps(
    {
      "modulus": int(payload["modulus"]),
      "target": int(payload["target"]),
      "state_bits": int(payload.get("state_bits", 0)),
      "rows": rows,
    },
    separators=(",", ":"),
  ).encode("ascii")
  return hashlib.sha256(canonical).hexdigest()


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
    "--root", type=Path, default=Path("research_results/linear_leaf")
  )
  args = parser.parse_args()
  root = args.root
  anf_by_key = {}
  for path in root.rglob("*.json"):
    try:
      payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
      continue
    if not isinstance(payload, dict):
      continue
    if payload.get("format") != "cryptoqubo.modular-state-anf.v1":
      continue
    fingerprint = payload.get("state_witness_sha256")
    if not fingerprint:
      continue
    key = (
      int(payload["modulus"]), int(payload["target"]), str(fingerprint)
    )
    rank = (
      int(payload["minimum_degree"]),
      int(payload["minimum_terms_at_degree"]),
    )
    if key not in anf_by_key or rank < anf_by_key[key][0]:
      anf_by_key[key] = rank, payload
  best = {}
  for path in root.rglob("*.json"):
    try:
      payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
      continue
    if not isinstance(payload, dict):
      continue
    if payload.get("format") != "cryptoqubo.modular-quotient-leaf.v1":
      continue
    result = payload.get("result") or {}
    coefficients = result.get("coefficients")
    if result.get("status") != "sat" or coefficients is None:
      continue
    key = int(payload["modulus"]), int(payload["target"])
    rank = (
      int(payload["input_variables"]) + int(payload["auxiliary_variables"]),
      max(map(abs, coefficients)),
      sum(value != 0 for value in coefficients),
    )
    anf_key = key + (_state_witness_fingerprint(payload),)
    anf = anf_by_key.get(anf_key, (None, None))[1]
    record = {
      "modulus": key[0],
      "target": key[1],
      "variables": rank[0],
      "input_variables": int(payload["input_variables"]),
      "auxiliary_variables": int(payload["auxiliary_variables"]),
      "maximum_coefficient": rank[1],
      "nonzero_coefficients": rank[2],
      "primitive_root": payload.get("primitive_root"),
      "witness": payload.get("witness"),
      "state_bits": payload.get("state_bits"),
      "state_witness_sha256": _state_witness_fingerprint(payload),
      "exponent_code": payload.get("exponent_code"),
      "exponent_offset": payload.get("exponent_offset", 0),
      "exponent_positions": payload.get("exponent_positions"),
      "exponent_linear_masks": payload.get("exponent_linear_masks"),
      "correction_products": payload.get("correction_products", []),
      "state_expression": (
        payload.get("state_expression")
        or (anf or {}).get("expression")
      ),
      "state_anf_degree": (anf or {}).get("minimum_degree"),
      "state_anf_terms": (anf or {}).get("minimum_terms_at_degree"),
      "path": path.relative_to(root).as_posix(),
    }
    previous = best.get(key)
    if previous is None or rank < previous[0]:
      best[key] = rank, record
  records = [best[key][1] for key in sorted(best)]
  catalog = {
    "format": "cryptoqubo.linear-leaf-summary.v1",
    "priority": ["variables", "maximum_coefficient", "nonzero_coefficients"],
    "entries": records,
  }
  (root / "catalog.json").write_text(
    json.dumps(catalog, indent=2) + "\n", encoding="utf-8"
  )
  lines = [
    "# modulus target vars (inputs+aux) max|Q| nnz state certificate"
  ]
  for record in records:
    products = ",".join(
      f"x{first}*y{second}"
      for first, second in record["correction_products"]
    )
    state = (
      f"state={record['state_expression']}"
      if record["state_expression"] else
      f"latent-{1 << int(record['state_bits'] or 2)}-color"
      if record["witness"] == "four_color" else
      f"products={products}"
      if products else
      "quotient-only"
      if record["witness"] == "quotient" else
      f"masks={record['exponent_linear_masks']}"
      if record["exponent_linear_masks"] is not None else
      f"bits={record['exponent_positions']}"
    )
    lines.append(
      f"p={record['modulus']} k={record['target']} "
      f"vars={record['variables']} "
      f"({record['input_variables']}+{record['auxiliary_variables']}) "
      f"max={record['maximum_coefficient']} "
      f"nnz={record['nonzero_coefficients']} "
      f"root={record['primitive_root']} "
      f"code={record['exponent_code']} "
      f"offset={record['exponent_offset']} {state} "
      f"file={record['path']}"
    )
  (root / "catalog.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
  print("\n".join(lines))


if __name__ == "__main__":
  main()

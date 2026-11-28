#!/usr/bin/env python3
"""Promote an exact one-state MIP result to the canonical leaf format."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.modular_quotient_leaf import (
  verify_modular_quotient_leaf_certificate,
)


def promote(
  payload: dict,
  source: str | None = None,
  *,
  allow_template_fallback: bool = False,
) -> dict:
  if payload.get("format") != "cryptoqubo.modular-quotient-one-state-mip.v1":
    raise ValueError("source is not a one-state modular quotient MIP result")
  result = payload.get("result") or {}
  if payload.get("status") != "sat" or result.get("status") != "sat":
    raise ValueError("source does not contain an exact SAT result")
  structured = any(
    value not in (None, "unrestricted")
    for value in (
      payload.get("state_boundary_template"),
      payload.get("base_chart_template"),
    )
  )
  if (
    structured
    and payload.get("exact_recovery")
    == "unrestricted-fixed-witness-fallback"
    and not allow_template_fallback
  ):
    raise ValueError(
      "structured source was rescued by unrestricted recovery; "
      "it is an exact leaf but not structural template evidence"
    )
  width = int(payload["residue_bits"])
  leaf = {
    "format": "cryptoqubo.modular-quotient-leaf.v1",
    "modulus": int(payload["modulus"]),
    "target": int(payload["target"]),
    "state_bits": 1,
    "residue_weights": tuple(1 << bit for bit in range(width)),
    "quotient_weights": tuple(map(int, payload["quotient_weights"])),
    "exponent_weights": (),
    "exponent_positions": (),
    "exponent_linear_masks": None,
    "witness": "four_color",
    "primitive_root": None,
    "exponent_code": None,
    "exponent_offset": 0,
    "scale": None,
    "color_witnesses": tuple(
      tuple(map(int, row)) for row in payload["state_witnesses"]
    ),
    "correction_products": (),
    "canonical_binary": True,
    "out_of_range_is_dont_care": True,
    "canonical_quotient": False,
    "input_variables": int(result["input_count"]),
    "auxiliary_variables": int(result["auxiliary_count"]),
    "provenance": {
      "source": source,
      "objective": payload.get("objective"),
      "state_boundary_template": payload.get("state_boundary_template"),
      "boundary_ratio": payload.get("boundary_ratio"),
      "base_chart_template": payload.get("base_chart_template"),
      "chart_channels": payload.get("chart_channels"),
      "operand_symmetry": payload.get("operand_symmetry"),
      "exact_recovery": payload.get("exact_recovery"),
      "achieved_margin": payload.get("achieved_margin"),
      "objective_bound": payload.get("objective_bound"),
      "mip_status": payload.get("mip_status"),
      "runtime": payload.get("runtime"),
      "learned_nogoods": payload.get("learned_nogoods"),
      "fixed_state_source": payload.get("fixed_state_source"),
    },
    "result": result,
  }
  valid, message = verify_modular_quotient_leaf_certificate(leaf)
  if not valid:
    raise ValueError(f"promoted certificate failed verification: {message}")
  leaf["promotion_verification"] = message
  return leaf


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("source", type=Path)
  parser.add_argument("--output", type=Path, required=True)
  parser.add_argument(
    "--allow-template-fallback", action="store_true",
    help=(
      "promote an exact unrestricted recovery from a failed template run; "
      "the provenance will still identify it as non-structural"
    ),
  )
  args = parser.parse_args()
  payload = json.loads(args.source.read_text(encoding="utf-8"))
  result = promote(
    payload,
    args.source.as_posix(),
    allow_template_fallback=bool(args.allow_template_fallback),
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  coefficients = result["result"]["coefficients"]
  print(json.dumps({
    "output": args.output.as_posix(),
    "maximum_coefficient": max(map(abs, coefficients)),
    "nonzero_coefficients": sum(value != 0 for value in coefficients),
    "verification": result["promotion_verification"],
  }))


if __name__ == "__main__":
  main()

#!/usr/bin/env python3
"""Summarize exact full-exposure state upper bounds beside trade bounds."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


LEAF_FORMAT = "cryptoqubo.modular-quotient-leaf.v1"


def _json_files(paths: list[Path]):
  for path in paths:
    if path.is_dir():
      yield from sorted(path.rglob("*.json"))
    elif path.is_file():
      yield path


def summarize(paths: list[Path], trade_ladder: Path) -> dict:
  trade_payload = json.loads(trade_ladder.read_text(encoding="utf-8"))
  trade = {
    int(record["modulus"]): record for record in trade_payload["records"]
  }
  exact_sat = {}
  for path in _json_files(paths):
    try:
      payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError):
      continue
    if payload.get("format") != LEAF_FORMAT:
      continue
    state_bits = payload.get("state_bits")
    if state_bits is None and payload.get("witness") == "quotient":
      # The original exact leaves predate the explicit state_bits field.
      # A quotient-only witness has no latent state by construction.
      state_bits = 0
    result = payload.get("result")
    if not isinstance(state_bits, int) or not isinstance(result, dict):
      continue
    if result.get("status") != "sat":
      continue
    if "exact exhaustive global verification passed" not in str(
      result.get("message", "")
    ):
      continue
    modulus = int(payload["modulus"])
    coefficients = tuple(result.get("coefficients") or ())
    candidate = {
      "state_bits": state_bits,
      "auxiliary_variables": int(payload["auxiliary_variables"]),
      "quotient_bits": len(payload.get("quotient_weights", ())),
      "quotient_weights": payload.get("quotient_weights", ()),
      "quotient_offset": int(payload.get("quotient_offset", 0)),
      "contextual_quotient": bool(payload.get("contextual_quotient", False)),
      "maximum_absolute_coefficient": max(map(abs, coefficients), default=0),
      "quadratic_coefficient_count": len(coefficients),
      "source": path.as_posix(),
    }
    key = (
      candidate["state_bits"],
      candidate["auxiliary_variables"],
      candidate["maximum_absolute_coefficient"],
      candidate["quadratic_coefficient_count"],
      candidate["source"],
    )
    previous = exact_sat.get(modulus)
    if previous is None or key < previous[0]:
      exact_sat[modulus] = key, candidate

  moduli = sorted(set(trade) | set(exact_sat))
  records = []
  for modulus in moduli:
    trade_record = trade.get(modulus, {})
    upper = exact_sat.get(modulus)
    records.append({
      "modulus": modulus,
      "residue_bits": (modulus - 1).bit_length(),
      "trade_state_lower_bound_for_fixed_bounded_quotient": (
        trade_record.get("minimum_trade_state_bits")
      ),
      "exact_full_state_upper_bound": (
        None if upper is None else upper[1]["state_bits"]
      ),
      "exact_full_leaf": None if upper is None else upper[1],
      "full_exposure_status": (
        "unresolved" if upper is None else "exact_upper_bound"
      ),
    })
  return {
    "format": "cryptoqubo.modular-full-state-ladder.v1",
    "trade_ladder": trade_ladder.as_posix(),
    "records": records,
    "scope": (
      "Full-state values are upper bounds backed by exact exhaustive global "
      "verification. Trade values are representation-specific necessary "
      "bounds and are not promoted to full-exposure minima."
    ),
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("paths", type=Path, nargs="+")
  parser.add_argument(
    "--trade-ladder", type=Path,
    default=Path("research_results/linear_leaf/trade_ladder.json"),
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  result = summarize(args.paths, args.trade_ladder)
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()

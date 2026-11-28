#!/usr/bin/env python3
"""Test the exact parent-state chart for the 3r-6 dyadic lift hypothesis."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import ExistentialModularMultiplicationProblem
from scripts.search_alternating_full_modular_qubo import truth_table
from scripts.search_parent_grammar_feasibility_first import (
  continuous_fixed_chart,
  verified_certificate,
)


def word_bits(word: int, width: int) -> tuple[int, ...]:
  return tuple((int(word) >> index) & 1 for index in range(width))


def row_number(bits) -> int:
  value = 0
  for bit in bits:
    value = (value << 1) | int(bit)
  return value


def atomic_json(path: Path, payload) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
    "--catalog", type=Path,
    default=ROOT / "sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json",
  )
  parser.add_argument("--source-modulus", type=int, default=256)
  parser.add_argument("--left-lift-mask", type=lambda text: int(text, 0), default=0)
  parser.add_argument("--right-lift-mask", type=lambda text: int(text, 0), default=0)
  parser.add_argument("--timeout", type=float, default=60.0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  source = args.source_modulus
  target = 2 * source
  entries = json.loads(args.catalog.read_text(encoding="utf-8"))["entries"]
  parent = next(
    row for row in entries
    if row.get("relation") == "fixed_product"
    and int(row.get("modulus", -1)) == source
    and int(row.get("target", -1)) == 1
    and not row.get("auxiliary_one_sets")
  )
  left_parent = tuple(map(int, parent["left_basis"]))
  right_parent = tuple(map(int, parent["right_basis"]))
  left = tuple(
    weight + source * ((args.left_lift_mask >> index) & 1)
    for index, weight in enumerate(left_parent)
  ) + (source, source)
  right = tuple(
    weight + source * ((args.right_lift_mask >> index) & 1)
    for index, weight in enumerate(right_parent)
  ) + (source,)
  problem = ExistentialModularMultiplicationProblem(
    target, 1, left, right, _coverage_proved=True,
  )
  bits, features, margins, _semantics, _groups = truth_table(problem)

  source_rows = {}
  for left_word, right_word, _auxiliary in parent["zero_minterms"]:
    left_bits = word_bits(left_word, len(left_parent))
    right_bits = word_bits(right_word, len(right_parent))
    residue = sum(
      weight * bit for weight, bit in zip(left_parent, left_bits)
    ) % source
    source_rows.setdefault(residue, (left_bits, right_bits))
  if len(source_rows) != source // 2:
    raise ValueError("source certificate does not expose every unit semantic")

  records = []
  # Two representations for each parity on the duplicated left high bit.
  policies = (
    ((0, 0), (1, 0)),
    ((0, 0), (0, 1)),
    ((1, 1), (1, 0)),
    ((1, 1), (0, 1)),
  )
  for policy_index, policy in enumerate(policies):
    selected = []
    for residue in range(1, target, 2):
      left_bits, right_bits = source_rows[residue % source]
      inverse = pow(residue, -1, target)
      left_low = sum(weight * bit for weight, bit in zip(left, left_bits))
      right_low = sum(weight * bit for weight, bit in zip(right, right_bits))
      left_parity = ((residue - left_low) // source) & 1
      right_parity = ((inverse - right_low) // source) & 1
      assignment = (*left_bits, *policy[left_parity], *right_bits, right_parity)
      row = row_number(assignment)
      if margins[row] != 0:
        raise AssertionError("constructed inherited row is not target-valid")
      selected.append(row)
    flat, report = continuous_fixed_chart(
      features, margins, tuple(selected), bound=0, timeout=args.timeout,
      threads=1, seed=target * 100 + policy_index,
    )
    record = {
      "policy": policy_index, "selected_rows": selected, "report": report,
      "status": report["status"],
    }
    if flat is not None:
      certificate, message = verified_certificate(
        target, left, right, selected, flat,
        f"dyadic_inherited_state_chart_policy_{policy_index}",
      )
      record["status"] = "sat" if certificate else "verification_failed"
      record["message"] = message
      record["certificate"] = certificate
    records.append(record)
    atomic_json(args.output, {
      "format": "cryptoqubo.dyadic-inherited-state-chart.v1",
      "source_modulus": source, "target_modulus": target,
      "left_lift_mask": args.left_lift_mask,
      "right_lift_mask": args.right_lift_mask,
      "left_basis": list(left), "right_basis": list(right),
      "records": records,
    })
    if record["status"] == "sat":
      break
  print(json.dumps({
    "source_modulus": source, "target_modulus": target,
    "statuses": [record["status"] for record in records],
  }, indent=2))


if __name__ == "__main__":
  main()

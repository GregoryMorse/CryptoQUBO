#!/usr/bin/env python3
"""Build a resumable coefficient-cap frontier for symmetric output gates."""

from __future__ import annotations

import argparse
from functools import lru_cache
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.bounded_symmetric_gate_qubo import (  # noqa: E402
  synthesize_bounded_symmetric_gate_portfolio,
)
from compiler.symmetric_qubo import (  # noqa: E402
  symmetric_gate_coefficient_two_qubo,
  symmetric_gate_qubo,
)


DEFAULT_OUTPUT = ROOT / "sat_qubo/data/qubo_symmetric_gate_bounded.json"


def _atomic_json(path: Path, value) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def _load_checkpoint(path: Path) -> dict[tuple[int, int, int], dict]:
  records = {}
  if not path.exists():
    return records
  for line in path.read_text(encoding="utf-8").splitlines():
    if not line.strip():
      continue
    record = json.loads(line)
    records[(record["input_count"], record["accept_mask"], record["cap"])] = record
  return records


def _append_checkpoint(path: Path, record: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  with path.open("a", encoding="utf-8") as stream:
    stream.write(json.dumps(record, separators=(",", ":")) + "\n")
    stream.flush()


@lru_cache(maxsize=None)
def _formula_records(width: int, accepted: tuple[int, ...]) -> tuple[dict, ...]:
  records = []
  for result in (
    symmetric_gate_qubo(width, accepted),
    symmetric_gate_coefficient_two_qubo(width, accepted),
  ):
    audit = result.audit()
    records.append({
      "source": "solver-free incumbent",
      **audit,
      "coefficients": list(result.encoding.coefficients or ()),
      "coefficient_order": "constant, linear, lexicographic quadratic pairs",
      "witness_by_weight": None,
    })
  return tuple(records)


def _solve_job(
    width: int, mask: int, cap: int, maximum_auxiliary: int,
    timeout: float, threads: int, polish: bool,
) -> dict:
  accepted = tuple(
    weight for weight in range(width + 1) if (mask >> weight) & 1
  )
  formulas = _formula_records(width, accepted)
  fitting_formulas = [
    formula for formula in formulas
    if formula["max_abs_coefficient"] <= cap
  ]
  formula = min(fitting_formulas, key=lambda record: (
    record["auxiliary_count"], record["max_abs_coefficient"],
    record["nnz"], record["l1"], record["construction"],
  )) if fitting_formulas else None
  formula_fits = formula is not None
  attempts = []
  best = formula if formula_fits else None
  search_stop = maximum_auxiliary
  if formula_fits:
    search_stop = min(search_stop, formula["auxiliary_count"] - 1)
  for auxiliary_count in range(max(0, search_stop + 1)):
    result = synthesize_bounded_symmetric_gate_portfolio(
      width, accepted, auxiliary_count, cap,
      timeout_per_gauge=timeout, threads=threads, polish=polish,
    )
    record = result.record()
    attempts.append({
      "auxiliary_count": auxiliary_count,
      "status": result.status,
      "seconds": result.seconds,
      "message": result.message,
    })
    if result.status == "sat":
      best = {"source": "exact symmetric synthesis", **record}
      break
  smaller = [
    attempt for attempt in attempts
    if best is None or attempt["auxiliary_count"] < best["auxiliary_count"]
  ]
  required_smaller = set(range(best["auxiliary_count"])) if best else set()
  decided_smaller = {
    attempt["auxiliary_count"] for attempt in smaller
    if attempt["status"] == "unsat"
  }
  minimum_proven = best is not None and decided_smaller == required_smaller
  return {
    "input_count": width,
    "accept_mask": mask,
    "accepted_weights": list(accepted),
    "cap": cap,
    "maximum_auxiliary_searched": maximum_auxiliary,
    "best": best,
    "minimum_auxiliary_proven_within_symmetric_model": minimum_proven,
    "attempts": attempts,
    "solver_free_incumbents": formulas,
  }


def build(records: list[dict], widths: tuple[int, ...], caps: tuple[int, ...]) -> dict:
  normalized = []
  for original in records:
    record = dict(original)
    accepted = tuple(record["accepted_weights"])
    formulas = _formula_records(record["input_count"], accepted)
    fitting = [
      formula for formula in formulas
      if formula["max_abs_coefficient"] <= record["cap"]
    ]
    formula = min(fitting, key=lambda row: (
      row["auxiliary_count"], row["max_abs_coefficient"],
      row["nnz"], row["l1"], row["construction"],
    )) if fitting else None
    incumbent = record.get("best")
    if formula is not None and (
      incumbent is None
      or (
        formula["auxiliary_count"], formula["max_abs_coefficient"],
        formula["nnz"], formula["l1"], formula["construction"],
      ) < (
        incumbent["auxiliary_count"],
        incumbent.get("max_abs_coefficient", incumbent.get(
          "maximum_absolute_coefficient", record["cap"]
        )),
        incumbent.get("nnz", incumbent.get("nonzero_coefficients", 10**18)),
        incumbent.get("l1", incumbent.get("l1_norm", 10**18)),
        incumbent.get("construction", incumbent.get("source", "")),
      )
    ):
      record["best"] = formula
    best = record.get("best")
    required = set(range(best["auxiliary_count"])) if best else set()
    exact_unsat = {
      attempt["auxiliary_count"] for attempt in record.get("attempts", ())
      if attempt["status"] == "unsat"
    }
    record["minimum_auxiliary_proven_within_symmetric_model"] = (
      best is not None and exact_unsat == required
    )
    record["solver_free_incumbents"] = formulas
    normalized.append(record)
  records = normalized
  entries = []
  for width in widths:
    for mask in range(1 << (width + 1)):
      by_cap = {
        record["cap"]: record for record in records
        if record["input_count"] == width and record["accept_mask"] == mask
      }
      if not by_cap:
        continue
      entries.append({
        "input_count": width,
        "accept_mask": mask,
        "accepted_weights": next(iter(by_cap.values()))["accepted_weights"],
        "coefficient_frontier": [by_cap[cap] for cap in caps if cap in by_cap],
      })
  return {
    "format": "cryptoqubo.bounded-symmetric-gate-catalog.v1",
    "scope": (
      "relations z=1[popcount(x) in K]; exact searches use arbitrary "
      "functional popcount witnesses and QUBOs symmetric within the two "
      "free-NOT input groups"
    ),
    "proof_scope": (
      "minimum claims are exact only inside the declared permutation-"
      "symmetric functional-witness model; SAT certificates are globally "
      "valid ordinary QUBOs"
    ),
    "priority": "coefficient cap, auxiliary count, max|Q|, nnz, L1",
    "widths": list(widths),
    "caps": list(caps),
    "entry_count": len(entries),
    "entries": entries,
  }


def summary(data: dict) -> str:
  lines = [
    "# Bounded symmetric-gate QUBO technology catalog (generated)",
    "# K: accepted popcounts; proven=minimum aux in the declared symmetric model",
  ]
  for entry in data["entries"]:
    parts = []
    for frontier in entry["coefficient_frontier"]:
      best = frontier["best"]
      if best is None:
        parts.append(f"Q<={frontier['cap']}:none/unknown")
        continue
      parts.append(
        f"Q<={frontier['cap']}:aux={best['auxiliary_count']},"
        f"Q={best['max_abs_coefficient'] if 'max_abs_coefficient' in best else best['maximum_absolute_coefficient']},"
        f"nnz={best['nnz'] if 'nnz' in best else best['nonzero_coefficients']},"
        f"proven={int(frontier['minimum_auxiliary_proven_within_symmetric_model'])},"
        f"source={best['source']}"
      )
    lines.append(
      f"n={entry['input_count']} mask={entry['accept_mask']} "
      f"K={tuple(entry['accepted_weights'])} | " + "; ".join(parts)
    )
  return "\n".join(lines) + "\n"


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--widths", type=int, nargs="+", default=(1, 2, 3, 4, 5, 6))
  parser.add_argument("--caps", type=int, nargs="+", default=(1, 2, 4))
  parser.add_argument("--maximum-auxiliary", type=int, default=None)
  parser.add_argument("--timeout-per-gauge", type=float, default=2.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--polish", action="store_true")
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--checkpoint", type=Path)
  parser.add_argument(
    "--merge-checkpoints", type=Path, nargs="+",
    help="merge completed JSONL shards without running new solver jobs",
  )
  parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
  args = parser.parse_args()
  widths = tuple(sorted(set(args.widths)))
  caps = tuple(sorted(set(args.caps)))
  if args.merge_checkpoints:
    merged = {}
    for path in args.merge_checkpoints:
      merged.update(_load_checkpoint(path))
    data = build(list(merged.values()), widths, caps)
    _atomic_json(args.output, data)
    args.output.with_suffix(".txt").write_text(summary(data), encoding="utf-8")
    print(f"merged {len(data['entries'])} function entries to {args.output}")
    return
  if args.shard_count < 1 or not 0 <= args.shard_index < args.shard_count:
    raise ValueError("invalid shard")
  checkpoint = args.checkpoint or args.output.with_suffix(
    f".shard-{args.shard_index}-of-{args.shard_count}.jsonl"
  )
  completed = _load_checkpoint(checkpoint)
  ordinal = 0
  for width in widths:
    maximum_auxiliary = (
      width if args.maximum_auxiliary is None else args.maximum_auxiliary
    )
    for mask in range(1 << (width + 1)):
      for cap in caps:
        belongs = ordinal % args.shard_count == args.shard_index
        ordinal += 1
        key = (width, mask, cap)
        if not belongs or key in completed:
          continue
        record = _solve_job(
          width, mask, cap, maximum_auxiliary,
          args.timeout_per_gauge, args.threads, args.polish,
        )
        _append_checkpoint(checkpoint, record)
        completed[key] = record
        best = record["best"]
        print(
          f"n={width} mask={mask} cap={cap} "
          + (
            f"aux={best['auxiliary_count']}"
            if best is not None else "unresolved"
          ),
          flush=True,
        )
  records = list(completed.values())
  data = build(records, widths, caps)
  _atomic_json(args.output, data)
  args.output.with_suffix(".txt").write_text(summary(data), encoding="utf-8")
  print(f"wrote {len(data['entries'])} function entries to {args.output}")


if __name__ == "__main__":
  main()

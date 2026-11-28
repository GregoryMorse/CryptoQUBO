#!/usr/bin/env python3
"""Synthesize exposed companions for the exact dyadic tenth-bit residual.

This is a deliberately narrow adapter around the legacy arbitrary-substitution
ideal-QUBO model.  The six residual inputs and its output bit are the original
relation variables; ``nsubs`` additional Boolean functions are discovered by
the solver and exposed as outputs of one reusable multi-output technology cell.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.qubo_encoding import iqp_ideal_qubo_encoding_allsubs  # noqa: E402


STRUCTURED_SIGNALS = (
  "h01", "v", "h03", "w3", "g0", "h05", "w5", "g2",
  "h02", "u", "c4", "w4", "g1", "cf",
)


def _structured_values(inputs: tuple[int, ...]) -> dict[str, int]:
  x0, x1, x2, x3, x4, x5 = inputs
  h01, v = x0 & x1, x0 ^ x1
  h03, w3 = x0 & x3, x0 ^ x3
  g0 = v & w3
  h05, w5 = x0 & x5, x0 ^ x5
  g2 = v & w5
  h02, u = x0 & x2, x0 ^ x2
  middle = x0 + x4 + g0
  c4, w4 = middle // 2, middle & 1
  g1 = u & w4
  cf = (x0 + g1 + g2) // 2
  return dict(zip(STRUCTURED_SIGNALS, (
    h01, v, h03, w3, g0, h05, w5, g2,
    h02, u, c4, w4, g1, cf,
  )))


def _known_signal(name: str):
  def signal(*original: int) -> int:
    return _structured_values(tuple(original[:6]))[name]
  return signal


def _known_truth_signal(code: int):
  def signal(*original: int) -> int:
    pattern = sum(bit << index for index, bit in enumerate(original[:6]))
    return (code >> pattern) & 1
  return signal


def _energy(
    coefficients: list[int], original: tuple[int, ...],
    auxiliary: tuple[int, ...],
) -> int:
  """Evaluate the legacy allsubs coefficient layout exactly."""
  cursor = len(original)
  result = sum(coefficients[index] * value
               for index, value in enumerate(original))
  for left in range(len(original)):
    for right in range(left + 1, len(original)):
      result += coefficients[cursor] * original[left] * original[right]
      cursor += 1
  for sub in auxiliary:
    for value in original:
      result += coefficients[cursor] * value * sub
      cursor += 1
  for sub in auxiliary:
    result += coefficients[cursor] * sub
    cursor += 1
  for left in range(len(auxiliary)):
    for right in range(left + 1, len(auxiliary)):
      result += coefficients[cursor] * auxiliary[left] * auxiliary[right]
      cursor += 1
  result += coefficients[cursor]
  assert cursor + 1 == len(coefficients)
  return result


def _relation(truth_words: tuple[int, ...]):
  def valid(*values: int) -> int:
    inputs, output = values[:-1], values[-1]
    pattern = sum(bit << index for index, bit in enumerate(inputs))
    return int(output == truth_words[pattern])
  return valid


def _verify(
    coefficients: list[int], substitution_numbers: list[int],
    truth_words: tuple[int, ...],
) -> dict:
  n = 7
  nsubs = len(substitution_numbers)
  valid = _relation(truth_words)
  minimum_gap = None
  selected_failures = []
  truth_tables = [[] for _ in substitution_numbers]
  for x_index, original in enumerate(itertools.product((0, 1), repeat=n)):
    energies = []
    for auxiliary in itertools.product((0, 1), repeat=nsubs):
      energies.append(_energy(coefficients, original, auxiliary))
    minimum = min(energies)
    expected = valid(*original)
    if expected:
      if minimum != 0:
        selected_failures.append({"row": list(original), "minimum": minimum})
    elif minimum <= 0:
      selected_failures.append({"row": list(original), "minimum": minimum})
    if not expected:
      minimum_gap = minimum if minimum_gap is None else min(minimum_gap, minimum)
    for index, number in enumerate(substitution_numbers):
      truth_tables[index].append((number >> x_index) & 1)
  return {
    "verified": not selected_failures,
    "minimum_invalid_gap": minimum_gap,
    "failures": selected_failures[:8],
    "substitution_truth_tables_lexicographic": truth_tables,
  }


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("target", type=Path)
  parser.add_argument("--gauge-index", type=int, default=0)
  parser.add_argument(
    "--gauge-family", choices=("affine-orbit", "minimum-support"),
    default="affine-orbit",
  )
  parser.add_argument("--companions", type=int, required=True)
  parser.add_argument(
    "--known-signal", action="append", choices=STRUCTURED_SIGNALS, default=[],
    help="Fix an exposed companion to a state from the residual factorization.",
  )
  parser.add_argument(
    "--known-truth-code", action="append", type=int, default=[],
    help="Fix an exposed companion by its 64-bit, little-endian truth table.",
  )
  parser.add_argument("--timeout", type=float, default=900.0)
  parser.add_argument("--threads", type=int, default=16)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  source = json.loads(args.target.read_text(encoding="utf-8"))
  if args.gauge_family == "affine-orbit":
    gauges = source["first_support_gauge_truth_candidates"]
  else:
    gauges = source["supports"]
  gauge = gauges[args.gauge_index]
  if "truth_words" in gauge:
    truth_words = tuple(int(value) for value in gauge["truth_words"])
  else:
    truth_code = int(gauge["truth_code"])
    truth_words = tuple((truth_code >> index) & 1 for index in range(64))
  if len(truth_words) != 64 or any(value not in (0, 1) for value in truth_words):
    raise ValueError("the selected gauge is not a total six-input Boolean function")

  started = time.monotonic()
  known_count = len(args.known_signal) + len(args.known_truth_code)
  if known_count > args.companions:
    raise ValueError("known companion count exceeds total companion count")
  solver_metadata = {}
  result = iqp_ideal_qubo_encoding_allsubs(
    _relation(truth_words), 7, args.companions,
    knownsubs=(
      [_known_signal(name) for name in args.known_signal]
      + [_known_truth_signal(code) for code in args.known_truth_code]
    ),
    time_limit=args.timeout, threads=args.threads,
    solver_metadata=solver_metadata,
  )
  elapsed = time.monotonic() - started
  record = {
    "format": "cryptoqubo.dyadic-residual-allsubs-cell.v1",
    "source": str(args.target),
    "gauge_family": args.gauge_family,
    "gauge_index": args.gauge_index,
    "input_names": source["supports"][0].get(
      "input_names", [f"x{i}" for i in range(6)]),
    "gauge": gauge,
    "truth_words": list(truth_words),
    "companions": args.companions,
    "known_signals": args.known_signal,
    "known_truth_codes": args.known_truth_code,
    "free_companions": args.companions - known_count,
    "timeout_seconds": args.timeout,
    "threads": args.threads,
    "elapsed_seconds": elapsed,
    "solver": solver_metadata,
  }
  if result is None:
    if solver_metadata.get("status") == "infeasible":
      record["status"] = "infeasible"
      record["status_note"] = "Exact infeasibility in the stated seeded family."
    elif elapsed >= 0.99 * args.timeout:
      record["status"] = "unknown_timeout"
      record["status_note"] = (
        "No incumbent was returned at the configured bound; this is not an "
        "infeasibility certificate."
      )
    else:
      record["status"] = "infeasible_or_unknown"
      record["status_note"] = (
        "The legacy backend does not expose its terminal proof status here."
      )
  else:
    coefficients, substitutions = result
    coefficients = [int(value) for value in coefficients]
    substitutions = [int(value) for value in substitutions]
    verification = _verify(coefficients, substitutions, truth_words)
    record.update({
      "status": "sat" if verification["verified"] else "invalid",
      "coefficients": coefficients,
      "max_abs_coefficient": max(map(abs, coefficients)),
      "nnz": sum(value != 0 for value in coefficients),
      "substitution_numbers": substitutions,
      "verification": verification,
    })
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: record[key] for key in (
    "status", "companions", "elapsed_seconds")}, indent=2))
  if record["status"] == "invalid":
    raise SystemExit(2)


if __name__ == "__main__":
  main()

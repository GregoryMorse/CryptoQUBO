#!/usr/bin/env python3
"""Exhaust complete quotient radices against modular octahedral trades.

For ``m`` positive sorted weights to cover every integer from zero through
``maximum``, they must and (when their total is large enough) do satisfy

``w[0] = 1`` and ``w[i] <= 1 + sum(w[:i])``.

This characterizes every fixed-width integer-covering basis, so the outer
enumeration is exhaustive. Each valid modular row may contextually choose any
subset representation of its quotient. A SAT model asks whether those choices,
with zero or more explicit state bits, give every octahedral trade a nonzero
auxiliary XOR syndrome.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.trade_qubo import octahedral_trade_hyperedges


def complete_bases(maximum: int, width: int):
  """Yield every sorted positive ``width``-basis covering ``0..maximum``."""

  maximum = int(maximum)
  width = int(width)
  if maximum < 0 or width < 0:
    raise ValueError("maximum and width must be nonnegative")

  def visit(prefix: tuple[int, ...], total: int):
    if len(prefix) == width:
      if total >= maximum:
        yield prefix
      return
    remaining = width - len(prefix)
    # Repeatedly choosing total+1 is the fastest possible coverage growth.
    if (total + 1) * (1 << remaining) - 1 < maximum:
      return
    lower = 1 if not prefix else prefix[-1]
    for weight in range(lower, total + 2):
      yield from visit(prefix + (weight,), total + weight)

  yield from visit((), 0)


def representations(value: int, basis: tuple[int, ...]) -> tuple[int, ...]:
  """Return bit masks whose subset sum is exactly ``value``."""

  return tuple(
    mask for mask in range(1 << len(basis))
    if sum(weight for bit, weight in enumerate(basis) if (mask >> bit) & 1)
    == value
  )


def modular_trade_problem(modulus: int):
  width = (modulus - 1).bit_length()
  rows = tuple(itertools.product((0, 1), repeat=2 * width))

  def values(row):
    return (
      sum(bit << index for index, bit in enumerate(row[:width])),
      sum(bit << index for index, bit in enumerate(row[width:])),
    )

  predicate = tuple(
    left < modulus and right < modulus and left * right % modulus == 1
    for row in rows for left, right in (values(row),)
  )
  care = tuple(
    left < modulus and right < modulus
    for row in rows for left, right in (values(row),)
  )
  trades = octahedral_trade_hyperedges(
    predicate, 2 * width, care_mask=care
  )
  valid_rows = tuple(index for index, value in enumerate(predicate) if value)
  quotient = {
    row: (values(rows[row])[0] * values(rows[row])[1] - 1) // modulus
    for row in valid_rows
  }
  pairs = {row: values(rows[row]) for row in valid_rows}
  return valid_rows, quotient, pairs, trades


def trade_coloring(
  basis: tuple[int, ...],
  valid_rows: tuple[int, ...],
  quotient: dict[int, int],
  trades: tuple[tuple[int, ...], ...],
  state_bits: int,
  subset_offset: int = 0,
) -> dict | None:
  """Return contextual representations and states satisfying every trade."""

  from pysat.card import CardEnc, EncType
  from pysat.formula import CNF, IDPool
  from pysat.solvers import Solver

  state_bits = int(state_bits)
  pool = IDPool()
  cnf = CNF()
  domains = {
    row: representations(quotient[row] + subset_offset, basis)
    for row in valid_rows
  }
  if any(not domain for domain in domains.values()):
    return None
  choices = {
    row: tuple(pool.id(("choice", row, index)) for index in range(len(domain)))
    for row, domain in domains.items()
  }
  qbits = {
    (row, bit): pool.id(("q", row, bit))
    for row in valid_rows for bit in range(len(basis))
  }
  states = {
    (row, bit): pool.id(("s", row, bit))
    for row in valid_rows for bit in range(state_bits)
  }
  for row in valid_rows:
    cnf.extend(CardEnc.equals(
      lits=list(choices[row]), bound=1, vpool=pool,
      encoding=EncType.seqcounter,
    ).clauses)
    for choice, mask in zip(choices[row], domains[row]):
      for bit in range(len(basis)):
        literal = qbits[row, bit]
        cnf.append([-choice, literal if (mask >> bit) & 1 else -literal])
  if valid_rows:
    for bit in range(state_bits):
      cnf.append([-states[valid_rows[0], bit]])

  def xor2(first: int, second: int) -> int:
    output = pool.id()
    cnf.append([-first, -second, -output])
    cnf.append([first, second, -output])
    cnf.append([first, -second, output])
    cnf.append([-first, second, output])
    return output

  def xor4(literals) -> int:
    first = xor2(literals[0], literals[1])
    second = xor2(literals[2], literals[3])
    return xor2(first, second)

  for trade_index, edge in enumerate(trades):
    syndrome = [
      xor4([qbits[row, bit] for row in edge])
      for bit in range(len(basis))
    ]
    syndrome.extend(
      xor4([states[row, bit] for row in edge])
      for bit in range(state_bits)
    )
    cnf.append(syndrome)

  with Solver(name="cadical195", bootstrap_with=cnf.clauses) as solver:
    if not solver.solve():
      return None
    positive = {literal for literal in solver.get_model() if literal > 0}
  return {
    "representations": tuple(
      {
        "semantic_row": row,
        "quotient": quotient[row],
        "mask": next(
          mask for choice, mask in zip(choices[row], domains[row])
          if choice in positive
        ),
        "state": sum(
          (states[row, bit] in positive) << (state_bits - 1 - bit)
          for bit in range(state_bits)
        ),
      }
      for row in valid_rows
    ),
  }


def analyze(
  modulus: int,
  radix_width: int,
  maximum_state_bits: int,
  bases: tuple[tuple[int, ...], ...] | None = None,
) -> dict:
  valid_rows, quotient, pairs, trades = modular_trade_problem(modulus)
  maximum_quotient = modulus - 2
  records = []
  first_witnesses = {}
  candidates = (
    complete_bases(maximum_quotient, radix_width)
    if bases is None else iter(bases)
  )
  for basis in candidates:
    if len(basis) != radix_width:
      raise ValueError("explicit basis width does not match radix width")
    if any(not representations(value, basis)
           for value in range(maximum_quotient + 1)):
      raise ValueError("explicit basis does not cover every quotient")
    domain_counts = tuple(
      len(representations(value, basis)) for value in range(maximum_quotient + 1)
    )
    minimum = None
    for state_bits in range(maximum_state_bits + 1):
      witness = trade_coloring(
        basis, valid_rows, quotient, trades, state_bits
      )
      if witness is not None:
        minimum = state_bits
        enriched = tuple(
          {
            **item,
            "x": pairs[item["semantic_row"]][0],
            "y": pairs[item["semantic_row"]][1],
          }
          for item in witness["representations"]
        )
        first_witnesses.setdefault(str(state_bits), {
          "basis": basis,
          "representations": enriched,
        })
        break
    records.append({
      "basis": basis,
      "total": sum(basis),
      "minimum_trade_state_bits": minimum,
      "minimum_quotient_representations": min(domain_counts),
      "total_quotient_representations": sum(domain_counts),
      "q1_representations": domain_counts[1],
      "q4_representations": domain_counts[4],
    })
  histogram = {
    str(state_bits): sum(
      record["minimum_trade_state_bits"] == state_bits for record in records
    )
    for state_bits in range(maximum_state_bits + 1)
  }
  histogram["unresolved"] = sum(
    record["minimum_trade_state_bits"] is None for record in records
  )
  return {
    "format": "cryptoqubo.modular-trade-radix-evasion.v1",
    "modulus": modulus,
    "radix_width": radix_width,
    "maximum_quotient": maximum_quotient,
    "basis_count": len(records),
    "trade_count": len(trades),
    "state_width_histogram": histogram,
    "records": tuple(records),
    "first_witnesses": first_witnesses,
    "scope": (
      "Exact for every sorted positive integer-covering quotient basis at the "
      "requested width and the complete octahedral trade layer. Higher signed "
      "circuits and full QUBO exposure are not tested."
    ),
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--radix-width", type=int)
  parser.add_argument("--maximum-state-bits", type=int, default=1)
  parser.add_argument(
    "--basis",
    help="analyze only this comma-separated explicit basis",
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  width = (
    (args.modulus - 1).bit_length()
    if args.radix_width is None else int(args.radix_width)
  )
  explicit = None
  if args.basis is not None:
    explicit = (tuple(int(item) for item in args.basis.split(",")),)
    if args.radix_width is None:
      width = len(explicit[0])
  result = analyze(
    args.modulus, width, int(args.maximum_state_bits), bases=explicit
  )
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()

#!/usr/bin/env python3
"""Learn an amortized state for a full interior diagonal column window."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import random
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.alternating_relation_exposure_qubo import (
  search_alternating_relation_qubo,
)
from compiler.multiplication_window_qubo import (
  make_multiplication_window_relation,
  multiplication_window_candidate_columns,
  multiplication_window_product_witnesses,
)


def _big_endian_bits(value: int, width: int) -> tuple[int, ...]:
  return tuple((value >> shift) & 1 for shift in reversed(range(width)))


def _transition_row(
  first: tuple[int, ...],
  second: tuple[int, ...],
  output: int,
  carry_in: int,
  carry_out: int,
  carry_bits: int,
) -> int:
  bits = (
    first
    + second
    + (output,)
    + _big_endian_bits(carry_in, carry_bits)
    + _big_endian_bits(carry_out, carry_bits)
  )
  return sum(bit << (len(bits) - 1 - index) for index, bit in enumerate(bits))


def composed_transition_seed(
  relation,
  transition_columns,
) -> tuple[tuple[int, ...], ...]:
  """Compose exact one-column witnesses across a diagonal window.

  The returned source state contains each column's local witness bits and the
  binary carry at every internal boundary.  It is therefore an exact,
  constructive starting codebook, not a heuristic collection of products.
  The current staircase experiment uses full interior diagonals, where every
  column contains exactly ``term_count`` products.
  """

  term_count = relation.first_bits
  if relation.start != term_count - 1:
    raise ValueError("the composed seed currently expects interior diagonals")
  carry_bits = (term_count - 1).bit_length()
  columns = tuple(tuple(map(int, column)) for column in transition_columns)
  expected_rows = 1 << (2 * term_count + 1 + 2 * carry_bits)
  if len(columns) != term_count - 1:
    raise ValueError("the transition certificate has the wrong state width")
  if any(len(column) != expected_rows for column in columns):
    raise ValueError("a transition truth column has the wrong length")

  state_width = relation.output_bits * len(columns)
  state_width += (relation.output_bits - 1) * carry_bits
  result = [[] for _ in range(state_width)]
  for valid, row_values in zip(relation.table, relation.row_values):
    if not valid:
      for target in result:
        target.append(0)
      continue
    left, right, carry, output, expected_carry_out = row_values
    state = []
    for window_offset, product_column in enumerate(
      range(relation.start, relation.stop)
    ):
      pairs = tuple(
        (first, product_column - first)
        for first in range(relation.first_bits)
        if 0 <= product_column - first < relation.second_bits
      )
      if len(pairs) != term_count:
        raise ValueError("the requested window contains a partial diagonal")
      first_values = tuple((left >> first) & 1 for first, _ in pairs)
      second_values = tuple((right >> second) & 1 for _, second in pairs)
      product_sum = sum(
        first_value * second_value
        for first_value, second_value in zip(first_values, second_values)
      )
      bit = (output >> window_offset) & 1
      next_carry = (carry + product_sum - bit) // 2
      if carry + product_sum != bit + 2 * next_carry:
        raise AssertionError("a valid window row has an invalid carry trace")
      local_row = _transition_row(
        first_values,
        second_values,
        bit,
        carry,
        next_carry,
        carry_bits,
      )
      state.extend(column[local_row] for column in columns)
      if window_offset + 1 < relation.output_bits:
        state.extend(_big_endian_bits(next_carry, carry_bits))
      carry = next_carry
    if carry != expected_carry_out:
      raise AssertionError("the composed carry trace has a bad boundary")
    if len(state) != state_width:
      raise AssertionError("the composed state has a bad width")
    for target, value in zip(result, state):
      target.append(value)
  return tuple(tuple(column) for column in result)


def projected_composed_transition_seed(
  relation,
  transition_columns,
  omitted_coordinate: int,
) -> tuple[tuple[int, ...], ...]:
  """Delete one coordinate from the exact composed source codebook."""

  source = composed_transition_seed(relation, transition_columns)
  if not 0 <= omitted_coordinate < len(source):
    raise ValueError("omitted coordinate is outside the source codebook")
  return tuple(
    column for index, column in enumerate(source)
    if index != omitted_coordinate
  )


def product_balance_seed(
  relation,
  absorbed_unit_product: int,
) -> tuple[tuple[tuple[int, ...], ...], tuple[str, ...]]:
  """Return the exact ``m*B-1`` product codebook of the global balance."""

  witnesses = multiplication_window_product_witnesses(
    relation, absorbed_unit_product
  )
  columns = tuple(
    tuple(
      ((left >> first) & 1) & ((right >> second) & 1)
      for left, right, _cin, _output, _cout in relation.row_values
    )
    for first, second in witnesses
  )
  return columns, tuple(f"a{first}*b{second}" for first, second in witnesses)


def projected_product_balance_seed(
  relation,
  absorbed_unit_product: int,
  omitted_coordinate: int,
) -> tuple[tuple[tuple[int, ...], ...], tuple[str, ...]]:
  """Delete one coordinate from the exact global product-balance source."""

  columns, names = product_balance_seed(relation, absorbed_unit_product)
  if not 0 <= omitted_coordinate < len(columns):
    raise ValueError("omitted coordinate is outside the product codebook")
  return (
    tuple(column for index, column in enumerate(columns) if index != omitted_coordinate),
    tuple(name for index, name in enumerate(names) if index != omitted_coordinate),
  )


def interior_diagonal_window(term_count: int, column_count: int):
  """Return a window containing ``column_count`` full ``term_count`` diagonals."""

  if term_count <= 0 or column_count <= 0:
    raise ValueError("term and column counts must be positive")
  carry_bits = (term_count - 1).bit_length()
  return make_multiplication_window_relation(
    term_count,
    term_count + column_count - 1,
    term_count - 1,
    term_count - 1 + column_count,
    carry_in_bits=carry_bits,
    carry_out_bits=carry_bits,
  )


def diagonal_window_seed(
  relation,
  auxiliary_count: int,
  kind: str,
  seed: int,
):
  """Select a balanced structural seed from products and internal carries."""

  if auxiliary_count <= 0:
    raise ValueError("auxiliary_count must be positive")
  candidates = multiplication_window_candidate_columns(relation)
  products = [(name, column) for name, column in candidates if "*" in name]
  carry_bits = [
    (name, column) for name, column in candidates
    if name.startswith("carry[") and ".b" in name
  ]
  thresholds = [
    (name, column) for name, column in candidates
    if name.startswith("carry[") and ">=" in name
  ]
  generator = random.Random(seed)
  generator.shuffle(products)
  generator.shuffle(carry_bits)
  generator.shuffle(thresholds)
  if kind == "products":
    pool = products
  elif kind == "carry-products":
    pool = carry_bits + products
  elif kind == "threshold-products":
    pool = thresholds + products
  elif kind == "mixed":
    pool = carry_bits + thresholds + products
    generator.shuffle(pool)
  else:
    raise ValueError(f"unknown seed kind {kind!r}")
  selected = []
  seen = set()
  for name, column in pool:
    if column in seen:
      continue
    selected.append((name, column))
    seen.add(column)
    if len(selected) == auxiliary_count:
      break
  if len(selected) != auxiliary_count:
    raise ValueError("candidate library is smaller than the requested state")
  return tuple(column for _name, column in selected), tuple(
    name for name, _column in selected
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("term_count", type=int)
  parser.add_argument("column_count", type=int)
  parser.add_argument("auxiliaries", type=int)
  parser.add_argument(
    "--seed-kind",
    choices=(
      "products", "carry-products", "threshold-products", "mixed", "random",
      "composed-drop",
      "product-balance-drop",
    ),
    default="carry-products",
  )
  parser.add_argument(
    "--transition-certificate",
    type=Path,
    help="exact one-column certificate used by composed-drop",
  )
  parser.add_argument(
    "--absorbed",
    type=int,
    default=0,
    help="first-column product absorbed by the exact global balance",
  )
  parser.add_argument(
    "--omit",
    type=int,
    help="source-state coordinate deleted by composed-drop",
  )
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--time-limit", type=float, default=1800)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  relation = interior_diagonal_window(args.term_count, args.column_count)
  if args.seed_kind == "random":
    columns = None
    names = ()
  elif args.seed_kind == "composed-drop":
    if args.transition_certificate is None or args.omit is None:
      parser.error("composed-drop needs --transition-certificate and --omit")
    payload = json.loads(
      args.transition_certificate.read_text(encoding="utf-8")
    )
    transition_columns = payload["result"]["auxiliary_truth_columns"]
    source = composed_transition_seed(relation, transition_columns)
    columns = projected_composed_transition_seed(
      relation, transition_columns, args.omit
    )
    if len(columns) != args.auxiliaries:
      parser.error(
        f"deleting one of {len(source)} source coordinates produces "
        f"{len(columns)} auxiliaries, not {args.auxiliaries}"
      )
    names = tuple(
      f"composed-state[{index}]"
      for index in range(len(source)) if index != args.omit
    )
  elif args.seed_kind == "product-balance-drop":
    if args.omit is None:
      parser.error("product-balance-drop needs --omit")
    columns, names = projected_product_balance_seed(
      relation, args.absorbed, args.omit
    )
    if len(columns) != args.auxiliaries:
      parser.error(
        f"the projected product balance has {len(columns)} coordinates, "
        f"not {args.auxiliaries}"
      )
  else:
    columns, names = diagonal_window_seed(
      relation, args.auxiliaries, args.seed_kind, args.seed
    )
  result = search_alternating_relation_qubo(
    relation.table,
    relation.input_count,
    args.auxiliaries,
    initial_auxiliary_truth_columns=columns,
    time_limit=args.time_limit,
    maximum_iterations=500,
    initial_rows=8192,
    separation_batch_size=8192,
    separation_rounds_per_iteration=4,
    perturb_groups=32,
    top_k=min(8, 1 << args.auxiliaries),
    seed=args.seed,
    stable_separation=True,
    progress=lambda event: print(json.dumps(event), flush=True),
  )
  payload = {
    "format": "cryptoqubo.diagonal-multiplication-window-search.v1",
    "term_count": args.term_count,
    "column_count": args.column_count,
    "carry_bits": (args.term_count - 1).bit_length(),
    "semantic_variables": relation.input_count,
    "local_auxiliaries": args.auxiliaries,
    "seed_kind": args.seed_kind,
    "seed_names": names,
    "transition_certificate": (
      None if args.transition_certificate is None
      else str(args.transition_certificate)
    ),
    "omitted_coordinate": args.omit,
    "absorbed_unit_product": args.absorbed,
    "seed": args.seed,
    "result": asdict(result),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(args.output)


if __name__ == "__main__":
  main()

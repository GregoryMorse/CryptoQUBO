#!/usr/bin/env python3
"""Rank modular-square radix pairs by a constructive shared-ANF QUBO cost."""

from __future__ import annotations

import argparse
import heapq
import itertools
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.factoring_qubo import find_valid_bases


def residue_words(modulus: int, basis: tuple[int, ...]) -> np.ndarray:
  words = np.arange(1 << len(basis), dtype=np.uint32)
  result = np.zeros(len(words), dtype=np.int16)
  for bit, weight in enumerate(basis):
    result += ((words >> bit) & 1).astype(np.int16) * weight
  return result % modulus


def output_codebooks(
  modulus: int,
  bases: list[tuple[int, ...]],
  policy: str,
) -> np.ndarray:
  result = np.full((len(bases), modulus), -1, dtype=np.int16)
  for row, basis in enumerate(bases):
    residues = residue_words(modulus, basis)
    for residue in range(modulus):
      candidates = np.flatnonzero(residues == residue)
      if not len(candidates):
        continue
      if policy == "lexicographic":
        selected = candidates[0]
      elif policy == "minimum_hamming":
        selected = min(
          map(int, candidates), key=lambda word: (word.bit_count(), word)
        )
      elif policy == "maximum_hamming":
        selected = min(
          map(int, candidates), key=lambda word: (-word.bit_count(), word)
        )
      else:
        raise ValueError(f"unknown codebook policy {policy!r}")
      result[row, residue] = selected
  return result


def mobius_columns(values: np.ndarray, input_width: int) -> np.ndarray:
  result = values.copy()
  columns = 1 << input_width
  for bit in range(input_width):
    block = 1 << (bit + 1)
    half = block >> 1
    shaped = result.reshape(*result.shape[:-1], columns // block, block)
    shaped[..., half:] ^= shaped[..., :half]
  return result


def shared_anf_cost(anf: np.ndarray) -> tuple[np.ndarray, ...]:
  """Return exact costs of the direct shared-monomial ANF construction."""

  output_count, columns = anf.shape[1:]
  input_width = columns.bit_length() - 1
  degrees = np.fromiter(
    (mask.bit_count() for mask in range(columns)),
    dtype=np.int8,
    count=columns,
  )
  nonlinear = degrees >= 2
  used_nonlinear = np.any(anf[..., nonlinear] != 0, axis=1)
  local_cost = np.array([
    max(0, math.ceil(math.log2(int(degree))) - 1)
    for degree in degrees[nonlinear]
  ], dtype=np.int16)
  product_local = used_nonlinear @ local_cost
  product_wires = used_nonlinear.sum(axis=1, dtype=np.int16)

  term_counts = anf.sum(axis=2, dtype=np.int16)
  xor_local = np.zeros_like(term_counts)
  positive = term_counts >= 2
  xor_local[positive] = np.floor(
    np.log2(term_counts[positive])
  ).astype(np.int16)

  # A sole nonlinear term can alias its AND output to the semantic output.
  terminal_aliases = np.zeros_like(used_nonlinear, dtype=bool)
  nonlinear_position = np.full(columns, -1, dtype=np.int16)
  nonlinear_position[np.flatnonzero(nonlinear)] = np.arange(
    np.count_nonzero(nonlinear), dtype=np.int16
  )
  for output in range(output_count):
    sole = term_counts[:, output] == 1
    if not np.any(sole):
      continue
    masks = np.argmax(anf[:, output, :], axis=1)
    rows = np.flatnonzero(sole & (degrees[masks] >= 2))
    terminal_aliases[rows, nonlinear_position[masks[rows]]] = True
  terminal_products = terminal_aliases.sum(axis=1, dtype=np.int16)

  auxiliaries = (
    product_local + product_wires - terminal_products
    + xor_local.sum(axis=1, dtype=np.int16)
  )
  nonlinear_terms = used_nonlinear.sum(axis=1, dtype=np.int16)
  total_terms = term_counts.sum(axis=1, dtype=np.int16)
  maximum_degree = np.max(
    np.where(np.any(anf != 0, axis=1), degrees, 0), axis=1
  )
  return auxiliaries, nonlinear_terms, total_terms, maximum_degree


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--input-width", type=int, required=True)
  parser.add_argument("--output-width", type=int, required=True)
  parser.add_argument("--limit", type=int, default=128)
  parser.add_argument("--input-enumeration-limit", type=int)
  parser.add_argument("--output-enumeration-limit", type=int)
  parser.add_argument(
    "--policies",
    default="lexicographic,minimum_hamming,maximum_hamming",
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  quadratic_residues = {
    value * value % args.modulus for value in range(args.modulus)
  }
  input_bases = [
    tuple(map(int, basis))
    for basis in itertools.islice(
      find_valid_bases(
        args.modulus,
        args.input_width,
        cover=set(range(args.modulus)),
        nowrap=False,
      ),
      args.input_enumeration_limit,
    )
    if all(basis)
  ]
  output_bases = [
    tuple(map(int, basis))
    for basis in itertools.islice(
      find_valid_bases(
        args.modulus,
        args.output_width,
        cover=quadratic_residues,
        nowrap=False,
      ),
      args.output_enumeration_limit,
    )
    if all(basis)
  ]
  policies = tuple(
    item.strip() for item in args.policies.split(",") if item.strip()
  )
  codebooks = {
    policy: output_codebooks(args.modulus, output_bases, policy)
    for policy in policies
  }
  best = []
  for input_basis in input_bases:
    input_residues = residue_words(args.modulus, input_basis)
    squared = input_residues * input_residues % args.modulus
    for policy, codebook in codebooks.items():
      words = codebook[:, squared]
      if np.any(words < 0):
        raise AssertionError("an output radix failed to cover a square")
      truth = (
        (words[:, None, :] >> np.arange(args.output_width)[None, :, None])
        & 1
      ).astype(np.uint8)
      anf = mobius_columns(truth, args.input_width)
      scores = shared_anf_cost(anf)
      for output_index in range(len(output_bases)):
        score = tuple(int(values[output_index]) for values in scores)
        item = (
          tuple(-value for value in score),
          input_basis,
          output_bases[output_index],
          policy,
          score,
        )
        if len(best) < args.limit:
          heapq.heappush(best, item)
        elif item > best[0]:
          heapq.heapreplace(best, item)

  ranked = sorted(best, reverse=True)
  payload = {
    "format": "cryptoqubo.square-radix-shared-anf-ranking",
    "modulus": args.modulus,
    "input_width": args.input_width,
    "output_width": args.output_width,
    "input_bases": len(input_bases),
    "output_bases": len(output_bases),
    "pairs_scored": len(input_bases) * len(output_bases) * len(policies),
    "score": [
      "constructive_auxiliaries",
      "shared_nonlinear_monomials",
      "total_anf_monomials",
      "maximum_degree",
    ],
    "ranked": [
      {
        "input_basis": list(input_basis),
        "output_basis": list(output_basis),
        "policy": policy,
        "score": list(score),
      }
      for _negative, input_basis, output_basis, policy, score in ranked
    ],
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  print(rendered, end="")
  if args.output is not None:
    path = args.output if args.output.is_absolute() else ROOT / args.output
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(rendered, encoding="utf-8")


if __name__ == "__main__":
  main()

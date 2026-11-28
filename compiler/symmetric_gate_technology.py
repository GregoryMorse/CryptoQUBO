"""Bounded-coefficient technology cells for arbitrary symmetric gates.

A Boolean gate is symmetric when its value depends only on the Hamming
weight of its (possibly complemented) input literals.  Thus every such gate
is identified by an arbitrary set ``K`` of accepted weights; intervals,
congruence classes, parity, majority, and isolated weights are only special
cases.

This module turns the generated exact catalog into a reusable technology
library.  Widths absent from the catalog retain solver-free fallbacks:

* max-|Q| <= 4 with one thermometer word;
* max-|Q| <= 2 with three synchronized thermometer words.

The catalog can improve those upper bounds, but the fallbacks prove that the
API covers every symmetric family at every fan-in without invoking a solver.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from itertools import product
import json
from pathlib import Path
from typing import Iterable, Sequence

from compiler.atom_qubo import AtomQuboEncoding
from compiler.symmetric_qubo import (
  SymmetricGateQubo,
  symmetric_gate_coefficient_two_qubo,
  symmetric_parity_gate_qubo,
  symmetric_gate_thermometer_qubo,
)


__all__ = [
  "SymmetricGateTechnologyCell",
  "best_symmetric_gate_cell",
  "load_symmetric_gate_technology",
  "recognize_symmetric_truth_table",
]


_DEFAULT_CATALOG = (
  Path(__file__).resolve().parents[1]
  / "sat_qubo" / "data" / "qubo_symmetric_gate_bounded.json"
)
_DEFAULT_STRUCTURED_CATALOG = (
  Path(__file__).resolve().parents[1]
  / "sat_qubo" / "data" / "qubo_structured_gate_bounded.json"
)


@dataclass(frozen=True)
class SymmetricGateTechnologyCell:
  input_count: int
  accepted_weights: tuple[int, ...]
  coefficient_cap: int
  auxiliary_count: int
  coefficients: tuple[int, ...]
  input_complements: tuple[int, ...]
  output_complement: bool
  selector_values: tuple[int, ...]
  maximum_absolute_coefficient: int
  nonzero_coefficients: int
  l1_norm: int
  source: str
  minimum_auxiliary_proven_within_symmetric_model: bool

  @property
  def physical_output_cost(self) -> int:
    """Output wire plus private witness variables used by this cell."""

    return 1 + self.auxiliary_count

  @property
  def accept_mask(self) -> int:
    return sum(1 << weight for weight in self.accepted_weights)

  @property
  def lexicographic_key(self) -> tuple[int, ...]:
    return (
      self.auxiliary_count,
      self.maximum_absolute_coefficient,
      self.nonzero_coefficients,
      self.l1_norm,
      len(self.input_complements),
      int(self.output_complement),
    )

  def as_gate(self) -> SymmetricGateQubo:
    """Expand the technology record into the ordinary audited gate object."""

    interface = self.input_count + 1
    physical_rows = tuple(product((0, 1), repeat=interface))
    columns = [[0] * len(physical_rows) for _ in range(self.auxiliary_count)]
    if len(self.selector_values) == self.input_count + 1:
      complemented = set(self.input_complements)
      accepted = set(self.accepted_weights)
      for row_index, bits in enumerate(physical_rows):
        weight = sum(
          bit ^ int(index in complemented)
          for index, bit in enumerate(bits[:-1])
        )
        semantic_output = bits[-1] ^ int(self.output_complement)
        if semantic_output != int(weight in accepted):
          continue
        witness = self.selector_values[weight]
        for index in range(self.auxiliary_count):
          columns[index][row_index] = (witness >> index) & 1
    construction = f"bounded symmetric technology cell: {self.source}"
    return SymmetricGateQubo(
      AtomQuboEncoding(
        "sat", interface, self.auxiliary_count, self.coefficients,
        tuple(tuple(column) for column in columns), (), 0, False, 0, 0,
        construction,
      ),
      self.input_count,
      self.accepted_weights,
      self.input_complements,
      self.output_complement,
      self.selector_values,
      construction,
    )

  def verify(self) -> bool:
    audit = self.as_gate().audit()
    return bool(audit["verified"]) and (
      audit["max_abs_coefficient"] <= self.coefficient_cap
    )


def _cell_from_gate(
    gate: SymmetricGateQubo,
    cap: int,
    source: str,
) -> SymmetricGateTechnologyCell:
  audit = gate.audit()
  encoding = gate.encoding
  if encoding.coefficients is None:
    raise AssertionError("solver-free symmetric gate has no coefficients")
  return SymmetricGateTechnologyCell(
    gate.logical_input_count,
    tuple(gate.accepted_weights),
    cap,
    encoding.auxiliary_count,
    tuple(encoding.coefficients),
    tuple(gate.input_complements),
    bool(gate.output_complement),
    tuple(gate.selector_values),
    int(audit["max_abs_coefficient"]),
    int(audit["nnz"]),
    int(audit["l1"]),
    source,
    False,
  )


@lru_cache(maxsize=4)
def load_symmetric_gate_technology(
    path: str | Path = _DEFAULT_CATALOG,
) -> dict[tuple[int, int, int], SymmetricGateTechnologyCell]:
  """Load verified best cells keyed by ``(fanin, accept_mask, cap)``."""

  catalog_path = Path(path)
  payloads = [json.loads(catalog_path.read_text(encoding="utf-8"))]
  if catalog_path.resolve() == _DEFAULT_CATALOG.resolve() \
      and _DEFAULT_STRUCTURED_CATALOG.exists():
    payloads.append(json.loads(
      _DEFAULT_STRUCTURED_CATALOG.read_text(encoding="utf-8")
    ))
  result: dict[tuple[int, int, int], SymmetricGateTechnologyCell] = {}
  raw_entries = []
  for payload in payloads:
    for entry in payload["entries"]:
      if "coefficient_frontier" in entry:
        raw_entries.extend(
          (entry, frontier) for frontier in entry["coefficient_frontier"]
        )
      else:
        raw_entries.append((entry, entry))
  for entry, frontier in raw_entries:
    input_count = int(entry["input_count"])
    mask = int(entry["accept_mask"])
    best = frontier.get("best")
    if not best or not best.get("verified"):
      continue
    cell = SymmetricGateTechnologyCell(
      input_count,
      tuple(map(int, best["accepted_weights"])),
      int(frontier["cap"]),
      int(best["auxiliary_count"]),
      tuple(map(int, best["coefficients"])),
      tuple(map(int, best.get("input_complements", ()))),
      bool(best.get("output_complement", False)),
      tuple(map(int, (
        best["witness_by_weight"]
        if best.get("witness_by_weight") is not None
        else best.get("selector_values", ())
      ))),
      int(
        best["maximum_absolute_coefficient"]
        if "maximum_absolute_coefficient" in best
        else best["max_abs_coefficient"]
      ),
      int(
        best["nonzero_coefficients"]
        if "nonzero_coefficients" in best else best["nnz"]
      ),
      int(best["l1_norm"] if "l1_norm" in best else best["l1"]),
      str(best["source"]),
      bool(frontier.get(
        "minimum_auxiliary_proven_within_symmetric_model", False
      )),
    )
    if not cell.verify():
      raise ValueError(
        f"symmetric technology cell failed audit: n={input_count}, "
        f"mask={mask}, cap={cell.coefficient_cap}"
      )
    key = (input_count, mask, cell.coefficient_cap)
    incumbent = result.get(key)
    if incumbent is None or cell.lexicographic_key < incumbent.lexicographic_key:
      result[key] = cell
  return result


def best_symmetric_gate_cell(
    input_count: int,
    accepted_weights: Iterable[int],
    coefficient_cap: int,
    *,
    catalog_path: str | Path = _DEFAULT_CATALOG,
) -> SymmetricGateTechnologyCell | None:
  """Return the best catalog/formula cell obeying ``coefficient_cap``.

  For every cap at least two this function is total: the universal max-Q2
  construction is always a candidate.  Cap one remains a finite catalog
  question and can therefore return ``None``.
  """

  accepted = tuple(sorted(set(map(int, accepted_weights))))
  if input_count < 1:
    raise ValueError("input_count must be positive")
  if any(weight < 0 or weight > input_count for weight in accepted):
    raise ValueError("accepted weights must lie in 0..input_count")
  if coefficient_cap < 1:
    raise ValueError("coefficient_cap must be positive")
  mask = sum(1 << weight for weight in accepted)
  candidates = [
    cell for (width, candidate_mask, cap), cell
    in load_symmetric_gate_technology(catalog_path).items()
    if width == input_count and candidate_mask == mask
    and cap <= coefficient_cap
    and cell.maximum_absolute_coefficient <= coefficient_cap
  ]
  odd = tuple(weight for weight in range(input_count + 1) if weight & 1)
  even = tuple(weight for weight in range(input_count + 1) if not weight & 1)
  if coefficient_cap >= 4 and accepted in (odd, even):
    try:
      candidates.append(_cell_from_gate(
        symmetric_parity_gate_qubo(
          input_count, even=accepted == even,
          coefficient_cap=coefficient_cap,
        ),
        coefficient_cap,
        "solver-free complete-radix parity-quotient square",
      ))
    except ValueError:
      pass
  if coefficient_cap >= 4:
    candidates.append(_cell_from_gate(
      symmetric_gate_thermometer_qubo(input_count, accepted),
      coefficient_cap,
      "solver-free one-thermometer formula",
    ))
  if coefficient_cap >= 2:
    candidates.append(_cell_from_gate(
      symmetric_gate_coefficient_two_qubo(input_count, accepted),
      coefficient_cap,
      "solver-free triplicated-thermometer formula",
    ))
  return min(candidates, key=lambda cell: cell.lexicographic_key) \
    if candidates else None


def recognize_symmetric_truth_table(
    truth_table: Sequence[int | bool],
) -> tuple[tuple[int, ...], tuple[int, ...], bool] | None:
  """Recognize symmetry after free input/output negation.

  Returns ``(accepted_weights, complemented_inputs, output_complement)``.
  Input permutation is implicit because accepted weights are symmetric.  The
  search is exhaustive over the ``2**n`` input gauges and both output gauges.
  """

  table = tuple(map(lambda value: int(bool(value)), truth_table))
  if not table or len(table) & (len(table) - 1):
    raise ValueError("truth table length must be a positive power of two")
  input_count = len(table).bit_length() - 1
  best = None
  for phases in range(1 << input_count):
    by_weight: list[int | None] = [None] * (input_count + 1)
    consistent = True
    for row, value in enumerate(table):
      weight = (row ^ phases).bit_count()
      if by_weight[weight] is None:
        by_weight[weight] = value
      elif by_weight[weight] != value:
        consistent = False
        break
    if not consistent:
      continue
    raw = tuple(int(value) for value in by_weight)
    for output_complement in (False, True):
      accepted = tuple(
        weight for weight, value in enumerate(raw)
        if value ^ int(output_complement)
      )
      complemented = tuple(
        bit for bit in range(input_count) if phases & (1 << bit)
      )
      candidate = (
        len(complemented), int(output_complement), accepted,
        complemented, output_complement,
      )
      if best is None or candidate < best:
        best = candidate
  if best is None:
    return None
  return best[2], best[3], best[4]

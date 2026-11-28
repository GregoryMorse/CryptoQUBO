"""Incumbent-bounded exact improvement for generalized-gate circuits.

The direct chain synthesizer is a SAT/MaxSAT search and does not accept a
traditional MIP-style solution start.  A known circuit is nevertheless a
strong seed: verify it, turn its auxiliary count into the hard bound
``cost(seed) - 1``, and search only for a strict improvement.  Repeating this
step gives an anytime monotone sequence and, when the bounded problem is
UNSAT, a proof of optimality inside the selected gate/topology family.

This module deliberately calls the result *family optimal*.  It does not
claim that a circuit-local nonnegative gadget decomposition contains every
ideal QUBO.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

from .generalized_gate_chain_maxsat import (
  synthesize_generalized_gate_chain_maxsat,
)
from .generalized_gate_qubo import GeneralizedGateCircuit


__all__ = [
  "SeededCircuitSynthesisResult",
  "improve_generalized_gate_incumbent",
]


@dataclass(frozen=True)
class SeededCircuitSynthesisResult:
  status: str
  circuit: GeneralizedGateCircuit
  initial_cost: int
  final_cost: int
  improvement_rounds: int
  explored_solver_variables: int
  hard_clauses: int
  elapsed: float
  family_optimal: bool
  message: str


def _normalize_allowed_patterns(
    input_count: int,
    output_count: int,
    allowed_output_patterns: Sequence[Sequence[int]],
    care_mask: int | None,
) -> tuple[tuple[frozenset[int], ...], int]:
  rows = 1 << input_count
  full_mask = (1 << rows) - 1
  mask = full_mask if care_mask is None else int(care_mask)
  if mask <= 0 or mask > full_mask:
    raise ValueError("care_mask must be a nonempty truth-table subset")
  if len(allowed_output_patterns) != rows:
    raise ValueError("allowed patterns need one entry per input row")
  limit = 1 << output_count
  allowed = tuple(
    frozenset(map(int, patterns)) for patterns in allowed_output_patterns
  )
  for row, patterns in enumerate(allowed):
    if not (mask & (1 << row)):
      continue
    if not patterns:
      raise ValueError("every cared row needs an allowed output word")
    if min(patterns) < 0 or max(patterns) >= limit:
      raise ValueError("an allowed output word has the wrong width")
  return allowed, mask


def _verify_incumbent(
    circuit: GeneralizedGateCircuit,
    input_count: int,
    output_count: int,
    allowed: tuple[frozenset[int], ...],
    mask: int,
) -> None:
  if len(circuit.semantic_inputs) != input_count:
    raise ValueError("incumbent input width disagrees with the problem")
  if len(circuit.semantic_outputs) != output_count:
    raise ValueError("incumbent output width disagrees with the problem")
  for row, patterns in enumerate(allowed):
    if not (mask & (1 << row)):
      continue
    bits = tuple((row >> bit) & 1 for bit in range(input_count))
    actual = sum(
      value << output
      for output, value in enumerate(circuit.evaluate(bits))
    )
    if actual not in patterns:
      raise ValueError(
        f"incumbent violates the allowed relation on input row {row}"
      )


def improve_generalized_gate_incumbent(
    input_count: int,
    output_count: int,
    allowed_output_patterns: Sequence[Sequence[int]],
    incumbent: GeneralizedGateCircuit,
    *,
    max_gates: int,
    care_mask: int | None = None,
    maximum_rounds: int | None = None,
) -> SeededCircuitSynthesisResult:
  """Strictly improve a verified circuit until UNSAT or a round limit.

  ``family_optimal`` means that no lower auxiliary-cost AND/XOR chain exists
  with at most ``max_gates`` gates under the constructive costs implemented by
  :mod:`compiler.generalized_gate_qubo`.
  """

  if max_gates < 1:
    raise ValueError("max_gates must be positive")
  if maximum_rounds is not None and maximum_rounds < 1:
    raise ValueError("maximum_rounds must be positive")
  allowed, mask = _normalize_allowed_patterns(
    input_count, output_count, allowed_output_patterns, care_mask,
  )
  _verify_incumbent(
    incumbent, input_count, output_count, allowed, mask,
  )
  initial_cost = incumbent.cost.total_auxiliaries
  current = incumbent
  rounds = 0
  variables = clauses = 0
  elapsed = 0.0

  while maximum_rounds is None or rounds < maximum_rounds:
    budget = current.cost.total_auxiliaries - 1
    if budget < 0:
      return SeededCircuitSynthesisResult(
        "optimal", current, initial_cost, 0, rounds,
        variables, clauses, elapsed, True,
        "zero auxiliary cost is globally minimal",
      )
    result = synthesize_generalized_gate_chain_maxsat(
      input_count,
      output_count,
      allowed_output_patterns,
      max_gates=max_gates,
      care_mask=care_mask,
      max_auxiliary_cost=budget,
    )
    variables += result.explored_states
    clauses += result.generated_gates
    elapsed += result.elapsed
    if result.status == "unsat":
      return SeededCircuitSynthesisResult(
        "optimal", current, initial_cost,
        current.cost.total_auxiliaries, rounds,
        variables, clauses, elapsed, True,
        (
          "no strict improvement exists in the bounded generalized-gate "
          "chain family"
        ),
      )
    if result.status != "sat" or result.circuit is None:
      return SeededCircuitSynthesisResult(
        "unknown", current, initial_cost,
        current.cost.total_auxiliaries, rounds,
        variables, clauses, elapsed, False,
        "bounded synthesis did not resolve",
      )
    if (
      result.circuit.cost.total_auxiliaries
      >= current.cost.total_auxiliaries
    ):
      raise AssertionError("bounded synthesis failed to improve incumbent")
    current = result.circuit
    rounds += 1

  return SeededCircuitSynthesisResult(
    "sat", current, initial_cost, current.cost.total_auxiliaries,
    rounds, variables, clauses, elapsed, False,
    "round limit reached with a strictly improved incumbent",
  )

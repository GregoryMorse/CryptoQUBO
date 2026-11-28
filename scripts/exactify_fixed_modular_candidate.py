#!/usr/bin/env python3
"""Exactify a retained fixed-product modular witness codebook.

Normalized discovery can find the discrete representative and auxiliary
color chosen for every semantic pair before floating coefficient recovery
succeeds.  This driver reloads that finite codebook and solves only the much
smaller integer coefficient model, trying increasing coefficient bounds.
"""

from __future__ import annotations

import argparse
import heapq
import json
from pathlib import Path
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  AffineModularMultiplicationProblem,
  ExistentialModularMultiplicationProblem,
  ModularQuboEncoding,
  synthesize_existential_modular_multiplication_qubo,
)
from scripts.search_complement_modular_qubo import ComplementInvariantCegar


def parse_bounds(text: str) -> tuple[int, ...]:
  bounds = tuple(int(value) for value in text.split(",") if value)
  if not bounds or any(bound < 1 for bound in bounds):
    raise argparse.ArgumentTypeError(
      "coefficient bounds must be positive integers"
    )
  return bounds


def save(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(
    json.dumps(payload, indent=2) + "\n", encoding="utf-8"
  )
  temporary.replace(path)


def qubo_energies(
    bits,
    coefficients,
):
  """Evaluate an aux=0 QUBO on a NumPy Boolean row matrix."""
  import numpy as np

  bits = np.asarray(bits, dtype=np.int64)
  coefficients = np.asarray(coefficients, dtype=np.int64)
  variables = bits.shape[1]
  position = variables
  energies = bits @ coefficients[:variables]
  for first in range(variables):
    for second in range(first + 1, variables):
      energies += (
        coefficients[position] * bits[:, first] * bits[:, second]
      )
      position += 1
  if position != len(coefficients) - 1:
    raise ValueError("coefficient count does not match the Boolean width")
  return energies + coefficients[-1]


def lazy_fixed_codebook_integer_qubo(
    problem: ExistentialModularMultiplicationProblem | AffineModularMultiplicationProblem,
    fixed_codebook,
    *,
    coefficient_bound: int,
    timeout: float,
    seed: int,
    threads: int,
    soft_memory_limit_gb: float,
    initial_rows: int = 4096,
    separation_batch: int = 4096,
    chunk_rows: int = 65536,
    candidate_groups=None,
    fixed_coefficients=None,
    constant_bound=None,
    initial_coefficients=None,
    minimize_max_coefficient=False,
) -> ModularQuboEncoding:
  """Exact bounded integer recovery with exhaustive lazy row separation.

  ``fixed_codebook`` pins one zero row per semantic.  Alternatively,
  ``candidate_groups`` maps each semantic to a nonempty finite set of valid
  rows. Nonnegative energy is imposed on every candidate; exact indicator
  selectors require at least one candidate to have zero energy. Unselected
  candidates may have arbitrarily large positive energy within the stated
  coefficient bounds. An aggregate energy-sum bound would be sufficient,
  but NOT necessary, and must not be used to exclude this existential family.
  """
  import gurobipy as gp
  import numpy as np

  started = time.monotonic()
  variables = problem.n
  pair_count = variables * (variables - 1) // 2
  coefficient_count = variables + pair_count + 1
  if constant_bound is None:
    constant_bound=coefficient_bound
  if constant_bound<0:
    raise ValueError('nonnegative explicit energy-constant bound required')
  model = gp.Model("lazy_fixed_modular_codebook")
  model.Params.OutputFlag = 0
  model.Params.IntegralityFocus = 1
  model.Params.MIPFocus = 1
  model.Params.Symmetry = 2
  model.Params.Seed = seed
  model.Params.Threads = threads
  model.Params.SoftMemLimit = soft_memory_limit_gb
  if not minimize_max_coefficient:
    model.Params.SolutionLimit = 1
  coefficients = model.addVars(
    coefficient_count,
    lb=-coefficient_bound,
    ub=coefficient_bound,
    vtype=gp.GRB.INTEGER,
    name="coefficient",
  )
  coefficients[coefficient_count-1].LB=-constant_bound
  coefficients[coefficient_count-1].UB=constant_bound
  maximum=None
  if minimize_max_coefficient:
    maximum=model.addVar(lb=0,ub=coefficient_bound,vtype=gp.GRB.INTEGER,name='physical_maximum')
    for index in range(coefficient_count-1):
      model.addLConstr(coefficients[index],gp.GRB.LESS_EQUAL,maximum)
      model.addLConstr(-coefficients[index],gp.GRB.LESS_EQUAL,maximum)
    model.setObjective(maximum,gp.GRB.MINIMIZE)
  if fixed_coefficients:
    for index, value in sorted(fixed_coefficients.items()):
      if not 0 <= int(index) < coefficient_count:
        raise ValueError(f"fixed coefficient index {index} is out of range")
      if abs(int(value)) > (constant_bound if int(index)==coefficient_count-1 else coefficient_bound):
        raise ValueError("fixed coefficient exceeds coefficient bound")
      model.addLConstr(
        coefficients[int(index)], gp.GRB.EQUAL, int(value),
        name=f"fixed_coefficient_{index}",
      )

  def features(bits):
    return (
      *bits,
      *(
        bits[first] * bits[second]
        for first in range(variables)
        for second in range(first + 1, variables)
      ),
      1,
    )

  active_words = set()

  if (fixed_codebook is None) == (candidate_groups is None):
    raise ValueError(
      "provide exactly one of fixed_codebook or candidate_groups"
    )

  def add_word(word: int, *, equality: bool = False) -> None:
    bits = tuple((word >> index) & 1 for index in range(variables))
    row = features(bits)
    expression = gp.quicksum(
      value * coefficients[index]
      for index, value in enumerate(row) if value
    )
    if equality:
      model.addLConstr(expression, gp.GRB.EQUAL, 0)
    elif word not in active_words:
      threshold = 0 if problem.is_valid(bits) else 1
      model.addLConstr(expression, gp.GRB.GREATER_EQUAL, threshold)
      active_words.add(word)

  selector_rows=[]
  if candidate_groups is None:
    for original in fixed_codebook.values():
      word = sum(int(bit) << index for index, bit in enumerate(original))
      add_word(word, equality=True)
  else:
    expected = set(problem.semantic_groups())
    if set(candidate_groups) != expected:
      raise ValueError("candidate groups must contain every semantic pair")
    for group_index, semantic in enumerate(sorted(candidate_groups)):
      originals = tuple(dict.fromkeys(tuple(map(int,row))for row in candidate_groups[semantic]))
      if not originals:
        raise ValueError(f"empty candidate group for {semantic}")
      expressions = []
      for original in originals:
        original = tuple(map(int, original))
        if not problem.is_valid(original):
          raise ValueError(f"invalid candidate representative for {semantic}")
        if problem.residues(original) != semantic:
          raise ValueError(f"candidate representative has wrong semantic")
        word = sum(bit << index for index, bit in enumerate(original))
        add_word(word)
        row = features(original)
        expressions.append(gp.quicksum(
          value * coefficients[index]
          for index, value in enumerate(row) if value
        ))
      selectors=model.addVars(len(expressions),vtype=gp.GRB.BINARY,
                              name=f"semantic_witness_{group_index}")
      for witness_index,expression in enumerate(expressions):
        model.addGenConstrIndicator(selectors[witness_index],True,expression,gp.GRB.EQUAL,0,
                                    name=f"semantic_zero_{group_index}_{witness_index}")
        selector_rows.append((selectors[witness_index],originals[witness_index]))
      model.addLConstr(gp.quicksum(selectors.values()),gp.GRB.GREATER_EQUAL,1,
                       name=f"semantic_group_{group_index}")

  word_count = 1 << variables
  stride = max(1, word_count // max(1, initial_rows))
  for word in range(0, word_count, stride):
    add_word(word)
  model.update()
  if initial_coefficients is not None:
    initial=tuple(initial_coefficients)
    if len(initial)!=coefficient_count or any(type(v)is not int for v in initial):
      raise ValueError('complete integer coefficient warm start required')
    if any(abs(v)>(constant_bound if i==coefficient_count-1 else coefficient_bound)for i,v in enumerate(initial)):
      raise ValueError('coefficient bounds exclude the warm start')
    for index,value in enumerate(initial):coefficients[index].Start=value
    if maximum is not None:maximum.Start=max(map(abs,initial[:-1]),default=0)
    for selector,original in selector_rows:
      selector.Start=int(int(qubo_energies([original],initial)[0])==0)
    if candidate_groups is not None and any(not any(int(qubo_energies([original],initial)[0])==0
          for original in candidate_groups[semantic])for semantic in candidate_groups):
      raise ValueError('warm start misses a required semantic group')
    if fixed_codebook is not None and any(int(qubo_energies([original],initial)[0])for original in fixed_codebook.values()):
      raise ValueError('warm start violates fixed zero care')
    model.update()

  left_width = len(problem.left_basis)
  left_basis = np.asarray(problem.left_basis, dtype=np.int64)
  right_basis = np.asarray(problem.right_basis, dtype=np.int64)
  shifts = np.arange(variables, dtype=np.uint64)
  rounds = 0
  while True:
    remaining = timeout - (time.monotonic() - started)
    if remaining <= 0:
      status = "timeout"
      break
    model.Params.TimeLimit = remaining
    model.optimize()
    if model.Status == gp.GRB.INFEASIBLE:
      status = "unsat"
      break
    if not model.SolCount:
      status = "timeout"
      break
    candidate = tuple(
      int(round(coefficients[index].X))
      for index in range(coefficient_count)
    )
    worst: list[tuple[int, int]] = []
    for start in range(0, word_count, chunk_rows):
      stop = min(start + chunk_rows, word_count)
      words = np.arange(start, stop, dtype=np.uint64)
      bits = (
        (words[:, np.newaxis] >> shifts[np.newaxis, :]) & 1
      ).astype(np.int64)
      energies = qubo_energies(bits, candidate)
      left = (getattr(problem,'left_offset',0)+bits[:, :left_width] @ left_basis) % problem.modulus
      right = (getattr(problem,'right_offset',0)+bits[:, left_width:] @ right_basis) % problem.modulus
      thresholds = (
        left * right % problem.modulus != problem.target
      ).astype(np.int64)
      deficits = thresholds - energies
      violating = np.flatnonzero(deficits > 0)
      if not len(violating):
        continue
      count = min(separation_batch, len(violating))
      selected = (
        violating
        if count == len(violating)
        else violating[
          np.argpartition(deficits[violating], -count)[-count:]
        ]
      )
      for index in selected:
        item = (int(deficits[index]), int(words[index]))
        if len(worst) < separation_batch:
          heapq.heappush(worst, item)
        elif item > worst[0]:
          heapq.heapreplace(worst, item)
    if not worst:
      if candidate_groups is None:
        witnesses = tuple(
          (semantic, tuple(original), ())
          for semantic, original in sorted(fixed_codebook.items())
        )
      else:
        witnesses = tuple(
          (
            semantic,
            min(
              (
                tuple(map(int, original))
                for original in candidate_groups[semantic]
                if int(qubo_energies(
                  [tuple(map(int, original))], candidate,
                )[0]) == 0
              ),
            ),
            (),
          )
          for semantic in sorted(candidate_groups)
        )
      model.dispose()
      return ModularQuboEncoding(
        n=problem.n,
        nsubs=0,
        coefficients=candidate,
        status="sat",
        message=(
          f"verified by exhaustive lazy separation in {rounds} rounds; "
          + ("exact indicator witness groups" if candidate_groups is not None else "fixed codebook")
        ),
        zero_witnesses=witnesses,
      )
    for _deficit, word in worst:
      add_word(word)
    rounds += 1
    model.update()
    print(json.dumps({
      "bound": coefficient_bound,
      "round": rounds,
      "active_rows": len(active_words),
      "worst_deficit": max(deficit for deficit, _word in worst),
      "seconds": round(time.monotonic() - started, 3),
    }), flush=True)

  model.dispose()
  return ModularQuboEncoding(
    n=problem.n,
    nsubs=0,
    coefficients=(),
    status=status,
    message=(
      f"lazy {'exact-indicator-group' if candidate_groups is not None else 'fixed-codebook'} "
      f"recovery {status} after {rounds} rounds"
    ),
  )


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("candidate", type=Path)
  parser.add_argument(
    "--coefficient-bounds",
    type=parse_bounds,
    default=(65_536, 1_048_576),
  )
  parser.add_argument("--timeout-per-bound", type=float, default=3600)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=8.0)
  parser.add_argument("--verbose", action="store_true")
  parser.add_argument(
    "--eager",
    action="store_true",
    help="use the legacy fully materialized Gurobi model",
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if args.timeout_per_bound <= 0:
    parser.error("timeout per bound must be positive")

  source = json.loads(args.candidate.read_text(encoding="utf-8"))
  candidate = source.get("candidate_zero_witnesses")
  selected_options = source.get("selected_options")
  if not candidate and not selected_options:
    parser.error(
      "the source has neither candidate_zero_witnesses nor selected_options"
    )
  problem = ExistentialModularMultiplicationProblem(
    int(source["modulus"]),
    int(source["target"]),
    tuple(map(int, source["left_basis"])),
    tuple(map(int, source["right_basis"])),
  )
  auxiliary_bits = int(source.get("auxiliary_bits", 0))
  if candidate:
    fixed_codebook = {
      tuple(map(int, semantic)): tuple(map(int, original))
      for semantic, original, _auxiliary in candidate
    }
    fixed_auxiliary_codebook = {
      tuple(map(int, semantic)): tuple(map(int, auxiliary))
      for semantic, _original, auxiliary in candidate
    }
  else:
    if auxiliary_bits:
      parser.error(
        "selected_options exactification currently requires zero auxiliaries"
      )
    complement = ComplementInvariantCegar(
      problem.modulus,
      problem.left_basis,
      problem.right_basis,
      target=problem.target,
      materialize_features=False,
    )
    fixed_codebook = complement.complete_codebook(
      tuple(map(int, selected_options))
    )
    fixed_auxiliary_codebook = {
      semantic: () for semantic in fixed_codebook
    }
    candidate = [
      (semantic, original, ())
      for semantic, original in sorted(fixed_codebook.items())
    ]

  attempts = []
  result = None
  for offset, bound in enumerate(args.coefficient_bounds):
    if auxiliary_bits == 0 and not args.eager:
      result = lazy_fixed_codebook_integer_qubo(
        problem,
        fixed_codebook,
        coefficient_bound=bound,
        timeout=args.timeout_per_bound,
        seed=args.seed + offset,
        threads=args.threads,
        soft_memory_limit_gb=args.soft_memory_limit_gb,
      )
    else:
      result = synthesize_existential_modular_multiplication_qubo(
        problem,
        auxiliary_bits,
        coefficient_bound=bound,
        timeout=args.timeout_per_bound,
        verbose=args.verbose,
        seed=args.seed + offset,
        threads=args.threads,
        soft_memory_limit_gb=args.soft_memory_limit_gb,
        fixed_codebook=fixed_codebook,
        fixed_auxiliary_codebook=fixed_auxiliary_codebook,
      )
    attempts.append({
      "coefficient_bound": bound,
      "status": result.status,
      "message": result.message,
    })
    if result.coefficients:
      break

  assert result is not None
  payload = {
    "relation": "fixed_product",
    "modulus": problem.modulus,
    "target": problem.target % problem.modulus,
    "left_basis": problem.left_basis,
    "right_basis": problem.right_basis,
    "original_bits": problem.n,
    "auxiliary_bits": auxiliary_bits,
    "status": result.status,
    "message": result.message,
    "source_candidate": str(args.candidate),
    "attempts": attempts,
    "coefficients": result.coefficients,
    "zero_witnesses": result.zero_witnesses,
    "candidate_zero_witnesses": candidate,
  }
  save(args.output, payload)
  print(json.dumps({
    "status": result.status,
    "coefficient_count": len(result.coefficients),
    "attempts": attempts,
    "output": str(args.output),
  }))


if __name__ == "__main__":
  main()

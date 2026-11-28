#!/usr/bin/env python3
"""Jointly synthesize a cyclic-mother codebook and its QUBO coefficients.

Unlike codebook CEGAR, this bounded formulation exposes all dependencies in a
single MILP.  Binary variables describe the antipodal free/mother sequences;
the exact radix equations constrain them.  Binary feature variables describe
the linear and quadratic moments of every selected inverse-pair row, and
standard binary-times-bounded-continuous envelopes impose zero energy.  The
ordinary QUBO inequalities for the complete Boolean cube remain linear in the
shared coefficient vector.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

import numpy as np

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  _primitive_integer_coefficients,
  qubo_energy,
  verify_existential_modular_multiplication_qubo,
)
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from scripts.analyze_inverse_pair_codebooks import (
  bits,
  ground_state_choices,
  representative_maps,
  symmetry_audit,
)
from scripts.search_cyclic_mother_modular_codebook import (
  decode_offset_solution,
  least_primitive_root,
  multi_mother_layout,
  offset_representation_system,
  offset_tied_coordinate_literal,
  parse_ints,
  verify_representation,
)
from scripts.search_modular_codebook_cegar import CodebookCegar


def selected_bit_literals(
    phase: int,
    *,
    prime: int,
    basis,
    tied_coordinates,
    offsets,
    operand_mode: str = "reflected_same",
    left_groups=None,
    left_group_offsets=None,
) -> tuple[tuple[int, int, int], ...]:
  """Return affine Boolean literals for ``F(phase) || F(-phase)``."""
  period = prime - 1
  half = period // 2
  tied_set = set(tied_coordinates)
  free = tuple(index for index in range(len(basis)) if index not in tied_set)
  multi_layout = None
  multi_left_blocks = None
  if left_groups is not None:
    if operand_mode != "left_mother_only":
      raise ValueError("multi-mother groups require left_mother_only mode")
    multi_layout, multi_left_blocks = multi_mother_layout(
      len(basis), left_groups, left_group_offsets
    )

  def literal(operand: int, coordinate: int, read_phase: int):
    if multi_layout is not None:
      from scripts.search_cyclic_mother_modular_codebook import antipodal_literal
      if operand == 0:
        block, shift = multi_layout[coordinate]
      else:
        block, shift = multi_left_blocks + coordinate, 0
      return antipodal_literal(block, read_phase + shift, half)
    if operand_mode == "reflected_same":
      return offset_tied_coordinate_literal(
        coordinate,
        read_phase,
        tied_coordinates=tied_coordinates,
        offsets=offsets,
        width=len(basis),
        half_period=half,
      )
    if operand_mode == "shared_mother":
      if coordinate in tied_set:
        block = 2 * len(free)
        shifted = read_phase + offsets[tied_coordinates.index(coordinate)]
      else:
        block = operand * len(free) + free.index(coordinate)
        shifted = read_phase
      from scripts.search_cyclic_mother_modular_codebook import antipodal_literal
      return antipodal_literal(block, shifted, half)
    if operand_mode == "left_mother_only":
      from scripts.search_cyclic_mother_modular_codebook import antipodal_literal
      if operand == 1:
        block = len(free) + 1 + coordinate
        return antipodal_literal(block, read_phase, half)
      if coordinate in tied_set:
        block = len(free)
        shifted = read_phase + offsets[tied_coordinates.index(coordinate)]
      else:
        block = free.index(coordinate)
        shifted = read_phase
      return antipodal_literal(block, shifted, half)
    if operand_mode == "separate_mothers":
      block_base = operand * (len(free) + 1)
      if coordinate in tied_set:
        block = block_base + len(free)
        shifted = read_phase + offsets[tied_coordinates.index(coordinate)]
      else:
        block = block_base + free.index(coordinate)
        shifted = read_phase
      from scripts.search_cyclic_mother_modular_codebook import antipodal_literal
      return antipodal_literal(block, shifted, half)
    raise ValueError(f"unknown operand mode {operand_mode!r}")

  result = []
  for operand, read_phase in enumerate((phase, (-phase) % period)):
    for coordinate in range(len(basis)):
      result.append(literal(operand, coordinate, read_phase))
  return tuple(result)


def operand_representation_system(
    prime: int,
    basis,
    generator: int,
    tied_coordinates,
    offsets,
    operand_mode: str,
    left_groups=None,
    left_group_offsets=None,
):
  """Build one or two residue representation systems for the operand mode."""
  if operand_mode == "reflected_same" and left_groups is None:
    return offset_representation_system(
      prime, basis, generator, tied_coordinates, offsets
    )
  period = prime - 1
  free_count = len(basis) - len(tied_coordinates)
  if left_groups is not None:
    _layout, left_blocks = multi_mother_layout(
      len(basis), left_groups, left_group_offsets
    )
    block_count = left_blocks + len(basis)
  else:
    block_count = (
      2 * free_count + 1
      if operand_mode == "shared_mother" else 2 * (free_count + 1)
    )
    if operand_mode == "left_mother_only":
      block_count = free_count + 1 + len(basis)
  variable_count = block_count * ((prime - 1) // 2)
  matrix = np.zeros((2 * period, variable_count), dtype=np.int16)
  rhs = np.zeros(2 * period, dtype=np.int16)
  for operand in range(2):
    for phase in range(period):
      # selected_bit_literals uses -phase for operand one, whereas this system
      # needs the direct representation of g**phase.  Pass -phase so that its
      # right readout is evaluated at +phase.
      probe = phase if operand == 0 else (-phase) % period
      row_literals = selected_bit_literals(
        probe,
        prime=prime,
        basis=basis,
        tied_coordinates=tied_coordinates,
        offsets=offsets,
        operand_mode=operand_mode,
        left_groups=left_groups,
        left_group_offsets=left_group_offsets,
      )
      start = operand * len(basis)
      constant = 0
      row = operand * period + phase
      for coordinate, weight in enumerate(basis):
        literal_constant, variable, sign = row_literals[start + coordinate]
        constant += int(weight) * literal_constant
        matrix[row, variable] += int(weight) * sign
      rhs[row] = pow(generator, phase, prime) - constant
  from scipy.sparse import csr_array
  return csr_array(matrix), rhs


def decode_operand_words(
    assignment,
    *,
    prime: int,
    basis,
    tied_coordinates,
    offsets,
    operand_mode: str,
    left_groups=None,
    left_group_offsets=None,
):
  """Decode direct-exponent left and right representation tables."""
  period = prime - 1
  tables = [[], []]
  for operand in range(2):
    for phase in range(period):
      probe = phase if operand == 0 else (-phase) % period
      literals = selected_bit_literals(
        probe,
        prime=prime,
        basis=basis,
        tied_coordinates=tied_coordinates,
        offsets=offsets,
        operand_mode=operand_mode,
        left_groups=left_groups,
        left_group_offsets=left_group_offsets,
      )
      start = operand * len(basis)
      tables[operand].append(tuple(
        constant + sign * assignment[variable]
        for constant, variable, sign
        in literals[start:start + len(basis)]
      ))
  return tuple(tuple(table) for table in tables)


def catalog_antipodal_right_words(
    prime: int, generator: int, cache_path: Path
) -> tuple[tuple[int, ...], ...]:
  """Extract a direct-residue right map from an antipodal catalog codebook."""
  cache = load_modular_cache(cache_path)
  entry = cache.get((prime, 1, False))
  if entry is None or entry[7]:
    raise ValueError(f"catalog has no zero-auxiliary target-one leaf p={prime}")
  choices = ground_state_choices(prime, entry)
  selected = None
  for representative_map in representative_maps(choices):
    audit = symmetry_audit(prime, entry, choices, representative_map)
    if audit["selected_map_complement_matches"] == prime - 1:
      selected = representative_map
      break
  if selected is None:
    raise ValueError(f"catalog leaf p={prime} has no antipodal representative map")
  width = int(entry[1])
  result = []
  for phase in range(prime - 1):
    right_residue = pow(generator, phase, prime)
    left_residue = pow(right_residue, -1, prime)
    right_word = selected[left_residue][1]
    result.append(bits(right_word, width))
  return tuple(result)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--prime", type=int, default=53)
  parser.add_argument("--basis", default="1,1,1,2,4,8,16,20")
  parser.add_argument("--tied", default="3,4,5")
  parser.add_argument("--offsets", default="0,51,50")
  parser.add_argument(
    "--left-mother-groups",
    help="semicolon-separated coordinate groups, e.g. '3,7;4,5'",
  )
  parser.add_argument(
    "--left-mother-offset-groups",
    help="semicolon-separated offsets matching --left-mother-groups",
  )
  parser.add_argument(
    "--operand-mode",
    choices=(
      "reflected_same", "shared_mother", "separate_mothers",
      "left_mother_only",
    ),
    default="left_mother_only",
  )
  parser.add_argument("--coefficient-bound", type=float, default=1024.0)
  parser.add_argument("--timeout", type=float, default=21600.0)
  parser.add_argument("--threads", type=int, default=16)
  parser.add_argument("--memory-gb", type=float, default=32.0)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--heuristics", type=float, default=0.5)
  parser.add_argument("--no-rel-heur-time", type=float, default=120.0)
  parser.add_argument("--cuts", type=int)
  parser.add_argument("--pump-passes", type=int, default=50)
  parser.add_argument(
    "--fix-right-from-catalog", action="store_true",
    help="in left_mother_only mode, fix the right map to an antipodal catalog map",
  )
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument(
    "--output", type=Path,
    default=ROOT / "research_results" / "fixed_modular_qubo"
    / "structured_cyclic_mother_joint_p53_20260803.json",
  )
  args = parser.parse_args()

  try:
    import gurobipy as gp
  except ImportError as error:
    raise RuntimeError("this joint formulation requires gurobipy") from error

  prime = args.prime
  basis = parse_ints(args.basis)
  tied = parse_ints(args.tied)
  offsets = parse_ints(args.offsets)
  left_groups = (
    tuple(parse_ints(group) for group in args.left_mother_groups.split(";"))
    if args.left_mother_groups else None
  )
  left_group_offsets = (
    tuple(
      parse_ints(group)
      for group in args.left_mother_offset_groups.split(";")
    )
    if args.left_mother_offset_groups else None
  )
  if (left_groups is None) != (left_group_offsets is None):
    raise ValueError("both multi-mother group arguments must be supplied")
  if len(tied) != len(offsets):
    raise ValueError("--tied and --offsets must have equal length")
  generator = least_primitive_root(prime)
  representation, rhs = operand_representation_system(
    prime, basis, generator, tied, offsets, args.operand_mode,
    left_groups, left_group_offsets,
  )
  problem = ExistentialModularMultiplicationProblem(
    prime, 1, tuple(basis), tuple(basis)
  )
  theory = CodebookCegar(problem)
  feature_count = theory.feature_matrix.shape[1]
  original_bits = problem.n
  expected_features = original_bits + original_bits * (original_bits - 1) // 2 + 1
  if feature_count != expected_features:
    raise RuntimeError("unexpected symmetry-reduced feature layout")

  model = gp.Model("structured_cyclic_mother_joint")
  model.Params.OutputFlag = 1
  model.Params.Threads = args.threads
  model.Params.SoftMemLimit = args.memory_gb
  model.Params.TimeLimit = args.timeout
  model.Params.Seed = args.seed
  model.Params.MIPFocus = 1
  model.Params.NumericFocus = 2
  model.Params.Heuristics = args.heuristics
  model.Params.NoRelHeurTime = min(args.no_rel_heur_time, args.timeout)
  model.Params.PumpPasses = args.pump_passes
  model.Params.RINS = 10
  if args.cuts is not None:
    model.Params.Cuts = args.cuts
  bound = float(args.coefficient_bound)

  master = model.addMVar(representation.shape[1], vtype=gp.GRB.BINARY, name="state")
  coefficient = model.addMVar(
    feature_count, lb=-bound, ub=bound, name="coefficient"
  )
  model.addMConstr(representation.astype(float), master, "=", rhs.astype(float))
  fixed_right_words = None
  if args.fix_right_from_catalog:
    if args.operand_mode != "left_mother_only":
      raise ValueError("--fix-right-from-catalog requires left_mother_only mode")
    fixed_right_words = catalog_antipodal_right_words(
      prime, generator, args.cache
    )
    half = (prime - 1) // 2
    free_count = len(basis) - len(tied)
    right_block_base = free_count + 1
    if left_groups is not None:
      _layout, right_block_base = multi_mother_layout(
        len(basis), left_groups, left_group_offsets
      )
    for phase in range(half):
      for coordinate in range(len(basis)):
        block = right_block_base + coordinate
        model.addConstr(
          master[block * half + phase]
          == fixed_right_words[phase][coordinate]
        )
  model.addMConstr(
    theory.feature_matrix.astype(float),
    coefficient,
    ">=",
    theory.margin,
    name="global_margin",
  )

  period = prime - 1
  selected_feature = model.addMVar(
    (period, feature_count), vtype=gp.GRB.BINARY, name="selected_feature"
  )
  product = model.addMVar(
    (period, feature_count), lb=-bound, ub=bound, name="coefficient_feature"
  )

  for phase in range(period):
    literals = selected_bit_literals(
      phase,
      prime=prime,
      basis=basis,
      tied_coordinates=tied,
      offsets=offsets,
      operand_mode=args.operand_mode,
      left_groups=left_groups,
      left_group_offsets=left_group_offsets,
    )
    expressions = [
      constant + sign * master[variable]
      for constant, variable, sign in literals
    ]
    feature = 0
    for expression in expressions:
      model.addConstr(selected_feature[phase, feature] == expression)
      feature += 1
    for first in range(original_bits):
      for second in range(first + 1, original_bits):
        first_literal = literals[first]
        second_literal = literals[second]
        if first_literal[1] == second_literal[1]:
          if first_literal == second_literal:
            model.addConstr(
              selected_feature[phase, feature] == expressions[first]
            )
          else:
            # The only other literals of one Boolean variable are complements.
            model.addConstr(selected_feature[phase, feature] == 0)
        else:
          model.addConstr(selected_feature[phase, feature] <= expressions[first])
          model.addConstr(selected_feature[phase, feature] <= expressions[second])
          model.addConstr(
            selected_feature[phase, feature]
            >= expressions[first] + expressions[second] - 1
          )
        feature += 1
    model.addConstr(selected_feature[phase, feature] == 1)
    if feature + 1 != feature_count:
      raise RuntimeError("selected feature construction has wrong width")

    # Exact envelope for product = coefficient * selected_binary_feature.
    model.addConstr(product[phase] <= bound * selected_feature[phase])
    model.addConstr(product[phase] >= -bound * selected_feature[phase])
    model.addConstr(
      product[phase] - coefficient
      <= bound * (1 - selected_feature[phase])
    )
    model.addConstr(
      product[phase] - coefficient
      >= -bound * (1 - selected_feature[phase])
    )
    model.addConstr(product[phase].sum() == 0, name=f"selected_zero_{phase}")

  model.setObjective(0.0)
  model.optimize()
  status_names = {
    gp.GRB.OPTIMAL: "sat",
    gp.GRB.INFEASIBLE: "infeasible_within_coefficient_bound",
    gp.GRB.TIME_LIMIT: "timeout",
    gp.GRB.MEM_LIMIT: "memory_limit",
    gp.GRB.INTERRUPTED: "interrupted",
  }
  payload = {
    "format": "cryptoqubo.structured-cyclic-mother-joint-milp",
    "prime": prime,
    "basis": basis,
    "generator": generator,
    "tied_coordinates": None if left_groups is not None else tied,
    "tied_weights": (
      None if left_groups is not None
      else tuple(basis[index] for index in tied)
    ),
    "offsets": None if left_groups is not None else offsets,
    "left_mother_groups": left_groups,
    "left_mother_offset_groups": left_group_offsets,
    "operand_mode": args.operand_mode,
    "right_map_fixed_from_catalog": args.fix_right_from_catalog,
    "coefficient_bound": bound,
    "status": status_names.get(model.Status, f"gurobi_status_{model.Status}"),
    "runtime_seconds": model.Runtime,
    "node_count": model.NodeCount,
    "solution_count": model.SolCount,
    "mip_gap": model.MIPGap if model.SolCount else None,
  }
  if model.SolCount:
    assignment = tuple(int(round(value)) for value in master.X)
    left_words, right_words = decode_operand_words(
      assignment,
      prime=prime,
      basis=basis,
      tied_coordinates=tied,
      offsets=offsets,
      operand_mode=args.operand_mode,
      left_groups=left_groups,
      left_group_offsets=left_group_offsets,
    )
    verify_representation(left_words, prime, basis, generator)
    verify_representation(right_words, prime, basis, generator)
    coefficients = _primitive_integer_coefficients(coefficient.X)
    verified, message, witnesses = (
      verify_existential_modular_multiplication_qubo(
        problem, coefficients, 0
      )
    )
    designed_zero_verified = all(
      qubo_energy(
        coefficients,
        tuple(left_words[phase])
        + tuple(right_words[(-phase) % (prime - 1)]),
      ) == 0
      for phase in range(prime - 1)
    )
    payload.update({
      "exact_integer_verified": verified,
      "designed_zero_rows_verified": designed_zero_verified,
      "verify_message": message,
      "max_abs_coefficient": max(map(abs, coefficients)),
      "nonzero_coefficients": sum(value != 0 for value in coefficients),
    })
    if verified and designed_zero_verified:
      payload["coefficients"] = coefficients
      payload["left_codewords_by_exponent"] = left_words
      payload["right_codewords_by_exponent"] = right_words
      payload["zero_witnesses"] = witnesses
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({
    key: payload[key] for key in (
      "status", "runtime_seconds", "node_count", "solution_count",
      "mip_gap",
    )
  }, indent=2))


if __name__ == "__main__":
  main()

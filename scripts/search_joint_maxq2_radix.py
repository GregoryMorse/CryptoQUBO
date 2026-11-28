#!/usr/bin/env python3
"""Jointly synthesize radix weights and a coefficient-two unit-product QUBO.

This is an existence search at one fixed pair of radix widths.  Unlike the
basis-pair catalog scanner, the radix weights, semantic representatives, and
QUBO coefficients are variables in one MILP.  The emitted QUBO has no
auxiliary variables.

The model uses one-hot decoded residues for every raw word on each side.  A
raw pair is semantically valid exactly when its decoded residues are a unit
inverse pair.  Its integral energy is globally nonnegative and is at least
one unless the pair is valid.  Finally, every unit inverse semantic is
required to select at least one valid zero-energy raw representative.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path
import sys
import time
from typing import Mapping, Sequence


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  qubo_energy,
  verify_existential_modular_multiplication_qubo,
)


COEFFICIENT_BOUND = 2


def atomic_json(path: Path, payload: Mapping) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def prime_power(value: int) -> tuple[int, int] | None:
  """Return ``(prime, exponent)`` iff ``value`` is a prime power."""
  if value < 2:
    return None
  divisor = next(
    (candidate for candidate in range(2, math.isqrt(value) + 1)
     if value % candidate == 0),
    None,
  )
  if divisor is None:
    return value, 1
  exponent = 0
  remainder = value
  while remainder % divisor == 0:
    exponent += 1
    remainder //= divisor
  return (divisor, exponent) if remainder == 1 else None


def unit_residues(modulus: int) -> tuple[int, ...]:
  return tuple(
    residue for residue in range(1, modulus)
    if math.gcd(residue, modulus) == 1
  )


def word_bits(width: int) -> tuple[tuple[int, ...], ...]:
  """Return little-endian Boolean words in increasing integer order."""
  return tuple(
    tuple((word >> bit) & 1 for bit in range(width))
    for word in range(1 << width)
  )


def qubo_feature_row(bits: Sequence[int]) -> tuple[int, ...]:
  """Return features in the repository's linear/pair/constant order."""
  bits = tuple(map(int, bits))
  return (
    *bits,
    *(
      bits[first] * bits[second]
      for first in range(len(bits))
      for second in range(first + 1, len(bits))
    ),
    1,
  )


def subset_residues(modulus: int, basis: Sequence[int]) -> set[int]:
  residues = {0}
  for weight in basis:
    residues |= {
      (residue + int(weight)) % modulus for residue in tuple(residues)
    }
  return residues


def verify_leaf(
    modulus: int,
    left_basis: Sequence[int],
    right_basis: Sequence[int],
    coefficients: Sequence[int],
) -> tuple[bool, str, tuple]:
  """Exhaustively verify the strict joint-lane certificate contract."""
  left = tuple(map(int, left_basis))
  right = tuple(map(int, right_basis))
  coefficients = tuple(map(int, coefficients))
  if prime_power(modulus) is None:
    return False, "modulus is not a prime power", ()
  if not left or not right:
    return False, "both radices must be nonempty", ()
  if any(not 1 <= weight < modulus for weight in (*left, *right)):
    return False, "radix weights must be nonzero modulo the modulus", ()
  if max(map(abs, coefficients), default=0) > COEFFICIENT_BOUND:
    return False, "a coefficient exceeds max|Q|=2", ()
  required = set(unit_residues(modulus))
  if not required <= subset_residues(modulus, left):
    return False, "left radix misses a unit residue", ()
  if not required <= subset_residues(modulus, right):
    return False, "right radix misses a unit residue", ()
  problem = ExistentialModularMultiplicationProblem(
    modulus, 1, left, right, _coverage_proved=True
  )
  return verify_existential_modular_multiplication_qubo(
    problem, coefficients, 0
  )


def language_accepts(language: int | None, word: int, width: int) -> bool:
  """Return whether ``word`` is legal; ``None`` denotes the full cube."""
  if language is None:
    return True
  if language < 0 or language >= 1 << (1 << width):
    raise ValueError("language mask is outside the fixed-width word universe")
  return bool((language >> word) & 1)


def verify_constrained_leaf(
    modulus: int,
    left_basis: Sequence[int],
    right_basis: Sequence[int],
    coefficients: Sequence[int],
    left_language: int | None,
    right_language: int | None,
) -> tuple[bool, str, tuple]:
  """Verify a globally nonnegative leaf under shared DFA legality filters."""
  left = tuple(map(int, left_basis))
  right = tuple(map(int, right_basis))
  q = tuple(map(int, coefficients))
  if any(not 1 <= weight < modulus for weight in (*left, *right)):
    return False, "radix weights must be nonzero modulo the modulus", ()
  if max(map(abs, q), default=0) > COEFFICIENT_BOUND:
    return False, "a coefficient exceeds max|Q|=2", ()
  witnesses: dict[int, tuple] = {}
  for left_word, left_bits in enumerate(word_bits(len(left))):
    left_legal = language_accepts(left_language, left_word, len(left))
    left_value = sum(
      bit * weight for bit, weight in zip(left_bits, left)
    ) % modulus
    for right_word, right_bits in enumerate(word_bits(len(right))):
      right_legal = language_accepts(
        right_language, right_word, len(right)
      )
      right_value = sum(
        bit * weight for bit, weight in zip(right_bits, right)
      ) % modulus
      energy = qubo_energy(q, (*left_bits, *right_bits), ())
      if energy < 0:
        return False, "QUBO is not globally nonnegative", ()
      if not (left_legal and right_legal):
        continue
      valid = (
        math.gcd(left_value, modulus) == 1
        and left_value * right_value % modulus == 1
      )
      if not valid and energy < 1:
        return False, "a legal invalid row has zero energy", ()
      if valid and energy == 0:
        witnesses.setdefault(
          left_value,
          ((left_value, right_value), (*left_bits, *right_bits), ()),
        )
  missing = set(unit_residues(modulus)) - witnesses.keys()
  if missing:
    return False, f"missing legal zero witnesses for {sorted(missing)}", ()
  return True, "verified constrained leaf", tuple(witnesses.values())


@dataclass
class JointModel:
  backend: str
  model: object
  left_weights: tuple[object, ...]
  right_weights: tuple[object, ...]
  coefficients: tuple[object, ...]
  energies: object
  left_decode: object
  right_decode: object
  left_values: tuple[object, ...]
  right_values: tuple[object, ...]
  left_carry: object
  right_carry: object
  matched_unit: object | None
  matched: object
  witnesses: object | None
  witness_code_bits: tuple[tuple[object, ...], ...]
  units: tuple[int, ...]
  left_words: tuple[tuple[int, ...], ...]
  right_words: tuple[tuple[int, ...], ...]


def build_joint_model(
    modulus: int,
    left_width: int,
    right_width: int,
    *,
    timeout: float,
    threads: int,
    seed: int,
    verbose: bool,
    constant: int | None = None,
    backend: str = "compact",
    left_language: int | None = None,
    right_language: int | None = None,
) -> JointModel:
  """Build an exact joint MILP at one fixed width allocation."""
  import gurobipy as gp
  from gurobipy import GRB

  if prime_power(modulus) is None:
    raise ValueError("modulus must be a prime power")
  if left_width < 1 or right_width < 1:
    raise ValueError("radix widths must be positive")
  units = unit_residues(modulus)
  # The all-zero word always decodes to residue zero, so only 2**width-1
  # words can cover unit residues.
  if (
      (1 << left_width) - 1 < len(units)
      or (1 << right_width) - 1 < len(units)
  ):
    raise ValueError("a radix side is too narrow to represent every unit")
  if constant not in (None, 1, 2):
    raise ValueError("constant must be 1, 2, or omitted")
  if backend not in {"compact", "eager"}:
    raise ValueError("backend must be 'compact' or 'eager'")

  model = gp.Model("joint_maxq2_radix")
  model.Params.OutputFlag = int(verbose)
  model.Params.Presolve = 2
  model.Params.MIPFocus = 1
  model.Params.IntegralityFocus = 1
  model.Params.Symmetry = 2
  model.Params.Seed = seed
  model.Params.Threads = threads
  model.Params.TimeLimit = timeout

  left_words = word_bits(left_width)
  right_words = word_bits(right_width)
  left_count = len(left_words)
  right_count = len(right_words)
  total_width = left_width + right_width
  feature_count = total_width * (total_width + 1) // 2 + 1

  left_weights = tuple(
    model.addVar(
      lb=1, ub=modulus - 1, vtype=GRB.INTEGER, name=f"left_weight_{bit}"
    )
    for bit in range(left_width)
  )
  right_weights = tuple(
    model.addVar(
      lb=1, ub=modulus - 1, vtype=GRB.INTEGER, name=f"right_weight_{bit}"
    )
    for bit in range(right_width)
  )
  # Paired unit scaling preserves every additive codebook and legality
  # language, hence this normalization remains WLOG.
  model.addConstr(left_weights[0] == 1, name="normalized_left_weight")
  # Coordinate sorting is sound only on the unrestricted cube.  A DFA can
  # give two positions different roles, so sorting there would delete valid
  # coordinate systems.
  if left_language is None and right_language is None:
    for bit in range(left_width - 1):
      model.addConstr(
        left_weights[bit] <= left_weights[bit + 1],
        name=f"sorted_left_{bit}",
      )
    for bit in range(right_width - 1):
      model.addConstr(
        right_weights[bit] <= right_weights[bit + 1],
        name=f"sorted_right_{bit}",
      )

  coefficients = tuple(
    model.addVar(
      lb=-COEFFICIENT_BOUND,
      ub=COEFFICIENT_BOUND,
      vtype=GRB.INTEGER,
      name=f"q_{column}",
    )
    for column in range(feature_count)
  )
  if constant is not None:
    model.addConstr(coefficients[-1] == constant, name="fixed_constant")
  else:
    # The all-zero raw pair decodes to (0,0), which is invalid for target one.
    model.addConstr(coefficients[-1] >= 1, name="invalid_zero_word")

  left_decode = model.addVars(
    left_count, modulus, vtype=GRB.BINARY, name="left_residue"
  )
  right_decode = model.addVars(
    right_count, modulus, vtype=GRB.BINARY, name="right_residue"
  )
  left_carry = model.addVars(
    left_count, lb=0, ub=left_width, vtype=GRB.INTEGER, name="left_carry"
  )
  right_carry = model.addVars(
    right_count, lb=0, ub=right_width, vtype=GRB.INTEGER, name="right_carry"
  )
  left_values = tuple(
    model.addVar(lb=0, ub=modulus - 1, vtype=GRB.INTEGER,
                 name=f"left_value_{word}")
    for word in range(left_count)
  )
  right_values = tuple(
    model.addVar(lb=0, ub=modulus - 1, vtype=GRB.INTEGER,
                 name=f"right_value_{word}")
    for word in range(right_count)
  )
  for word, bits in enumerate(left_words):
    model.addConstr(
      gp.quicksum(left_decode[word, residue] for residue in range(modulus)) == 1,
      name=f"left_onehot_{word}",
    )
    model.addConstr(
      gp.quicksum(bits[bit] * left_weights[bit] for bit in range(left_width))
      == gp.quicksum(
        residue * left_decode[word, residue] for residue in range(modulus)
      ) + modulus * left_carry[word],
      name=f"left_decode_{word}",
    )
    model.addConstr(
      left_values[word] == gp.quicksum(
        residue * left_decode[word, residue] for residue in range(modulus)
      ),
      name=f"left_value_definition_{word}",
    )
  for word, bits in enumerate(right_words):
    model.addConstr(
      gp.quicksum(right_decode[word, residue] for residue in range(modulus)) == 1,
      name=f"right_onehot_{word}",
    )
    model.addConstr(
      gp.quicksum(bits[bit] * right_weights[bit] for bit in range(right_width))
      == gp.quicksum(
        residue * right_decode[word, residue] for residue in range(modulus)
      ) + modulus * right_carry[word],
      name=f"right_decode_{word}",
    )
    model.addConstr(
      right_values[word] == gp.quicksum(
        residue * right_decode[word, residue] for residue in range(modulus)
      ),
      name=f"right_value_definition_{word}",
    )

  # Energy variables are continuous but equal integer linear expressions, so
  # every feasible value is integral without adding needless branch variables.
  maximum_energy = 2 * feature_count
  energies = model.addVars(
    left_count, right_count,
    lb=0, ub=maximum_energy, vtype=GRB.CONTINUOUS, name="energy",
  )
  for left_word, left_bits in enumerate(left_words):
    for right_word, right_bits in enumerate(right_words):
      features = qubo_feature_row((*left_bits, *right_bits))
      model.addConstr(
        energies[left_word, right_word]
        == gp.quicksum(
          feature * coefficients[column]
          for column, feature in enumerate(features) if feature
        ),
        name=f"energy_definition_{left_word}_{right_word}",
      )

  matched = model.addVars(
    left_count, right_count, vtype=GRB.BINARY, name="matched"
  )
  matched_unit = None
  witnesses = None
  witness_code_bits: tuple[tuple[object, ...], ...] = ()
  if backend == "eager":
    # Reference formulation: explicitly instantiate every semantic match and
    # every possible semantic witness.  It is exact but much larger.
    matched_unit = model.addVars(
      left_count, right_count, len(units),
      vtype=GRB.BINARY, name="matched_unit",
    )
    witnesses = model.addVars(
      left_count, right_count, len(units),
      vtype=GRB.BINARY, name="zero_witness",
    )
    for left_word in range(left_count):
      for right_word in range(right_count):
        for unit_index, unit in enumerate(units):
          inverse = pow(unit, -1, modulus)
          indicator = matched_unit[left_word, right_word, unit_index]
          left_label = left_decode[left_word, unit]
          right_label = right_decode[right_word, inverse]
          model.addConstr(indicator <= left_label)
          model.addConstr(indicator <= right_label)
          model.addConstr(indicator >= left_label + right_label - 1)
          witness = witnesses[left_word, right_word, unit_index]
          model.addConstr(witness <= indicator)
          model.addConstr(
            energies[left_word, right_word]
            <= maximum_energy * (1 - witness)
          )
        model.addConstr(
          matched[left_word, right_word]
          == gp.quicksum(
            matched_unit[left_word, right_word, unit_index]
            for unit_index in range(len(units))
          ),
          name=f"matched_definition_{left_word}_{right_word}",
        )
        if (
            language_accepts(left_language, left_word, left_width)
            and language_accepts(right_language, right_word, right_width)
        ):
          model.addConstr(
            energies[left_word, right_word]
            >= 1 - matched[left_word, right_word],
            name=f"invalid_gap_{left_word}_{right_word}",
          )
    for unit_index, unit in enumerate(units):
      model.addConstr(
        gp.quicksum(
          witnesses[left_word, right_word, unit_index]
          for left_word in range(left_count)
          for right_word in range(right_count)
          if language_accepts(left_language, left_word, left_width)
          and language_accepts(right_language, right_word, right_width)
        ) >= 1,
        name=f"semantic_zero_{unit}",
      )
  else:
    # Compact exact validity channel.  When the left word decodes to a unit
    # a, these inequalities reduce to matched <= R[a^-1] and
    # matched >= R[a^-1].  A nonunit left residue forces matched to zero.
    left_unit_sums = tuple(
      gp.quicksum(left_decode[word, unit] for unit in units)
      for word in range(left_count)
    )
    for left_word in range(left_count):
      for right_word in range(right_count):
        validity = matched[left_word, right_word]
        model.addConstr(validity <= left_unit_sums[left_word])
        for unit in units:
          left_label = left_decode[left_word, unit]
          right_label = right_decode[
            right_word, pow(unit, -1, modulus)
          ]
          model.addConstr(validity >= left_label + right_label - 1)
          model.addConstr(validity <= 1 - left_label + right_label)
        if (
            language_accepts(left_language, left_word, left_width)
            and language_accepts(right_language, right_word, right_width)
        ):
          model.addConstr(
            energies[left_word, right_word] >= 1 - validity,
            name=f"invalid_gap_{left_word}_{right_word}",
          )

    # Gurobi has no Element constraint.  Select one raw witness directly as
    # d Boolean code bits.  Small exact product linearizations impose its two
    # radix equations and zero QUBO energy.  This costs O(phi(n)*d^2) helper
    # variables instead of O(phi(n)*2^d) witness selectors.  These are MILP
    # search variables, not auxiliary variables in the emitted QUBO.
    semantic_codes = []
    for unit_index, unit in enumerate(units):
      code = tuple(
        model.addVar(vtype=GRB.BINARY, name=f"witness_{unit}_bit_{bit}")
        for bit in range(total_width)
      )
      semantic_codes.append(code)

      for rejected in range(1 << left_width):
        if language_accepts(left_language, rejected, left_width):
          continue
        model.addConstr(
          gp.quicksum(
            (1 - code[bit]) if (rejected >> bit) & 1 else code[bit]
            for bit in range(left_width)
          ) >= 1,
          name=f"witness_{unit}_left_legal_{rejected}",
        )
      for rejected in range(1 << right_width):
        if language_accepts(right_language, rejected, right_width):
          continue
        model.addConstr(
          gp.quicksum(
            (1 - code[left_width + bit])
            if (rejected >> bit) & 1 else code[left_width + bit]
            for bit in range(right_width)
          ) >= 1,
          name=f"witness_{unit}_right_legal_{rejected}",
        )

      left_weighted = []
      for bit in range(left_width):
        product = model.addVar(
          lb=0, ub=modulus - 1, vtype=GRB.INTEGER,
          name=f"witness_{unit}_left_weighted_{bit}",
        )
        model.addConstr(product <= left_weights[bit])
        model.addConstr(product <= (modulus - 1) * code[bit])
        model.addConstr(
          product >= left_weights[bit] - (modulus - 1) * (1 - code[bit])
        )
        left_weighted.append(product)
      left_semantic_carry = model.addVar(
        lb=0, ub=left_width, vtype=GRB.INTEGER,
        name=f"witness_{unit}_left_carry",
      )
      model.addConstr(
        gp.quicksum(left_weighted)
        == unit + modulus * left_semantic_carry,
        name=f"witness_{unit}_left_decode",
      )

      inverse = pow(unit, -1, modulus)
      right_weighted = []
      for offset in range(right_width):
        bit = left_width + offset
        product = model.addVar(
          lb=0, ub=modulus - 1, vtype=GRB.INTEGER,
          name=f"witness_{unit}_right_weighted_{offset}",
        )
        model.addConstr(product <= right_weights[offset])
        model.addConstr(product <= (modulus - 1) * code[bit])
        model.addConstr(
          product >= right_weights[offset] - (modulus - 1) * (1 - code[bit])
        )
        right_weighted.append(product)
      right_semantic_carry = model.addVar(
        lb=0, ub=right_width, vtype=GRB.INTEGER,
        name=f"witness_{unit}_right_carry",
      )
      model.addConstr(
        gp.quicksum(right_weighted)
        == inverse + modulus * right_semantic_carry,
        name=f"witness_{unit}_right_decode",
      )

      feature_bits = list(code)
      for first in range(total_width):
        for second in range(first + 1, total_width):
          pair_bit = model.addVar(
            vtype=GRB.BINARY,
            name=f"witness_{unit}_pair_{first}_{second}",
          )
          model.addConstr(pair_bit <= code[first])
          model.addConstr(pair_bit <= code[second])
          model.addConstr(pair_bit >= code[first] + code[second] - 1)
          feature_bits.append(pair_bit)
      selected_terms = []
      for column, feature_bit in enumerate(feature_bits):
        selected = model.addVar(
          lb=-COEFFICIENT_BOUND,
          ub=COEFFICIENT_BOUND,
          vtype=GRB.INTEGER,
          name=f"witness_{unit}_qfeature_{column}",
        )
        coefficient = coefficients[column]
        bound = COEFFICIENT_BOUND
        model.addConstr(selected <= bound * feature_bit)
        model.addConstr(selected >= -bound * feature_bit)
        model.addConstr(selected <= coefficient + bound * (1 - feature_bit))
        model.addConstr(selected >= coefficient - bound * (1 - feature_bit))
        selected_terms.append(selected)
      model.addConstr(
        gp.quicksum(selected_terms) + coefficients[-1] == 0,
        name=f"witness_{unit}_zero_energy",
      )
    witness_code_bits = tuple(semantic_codes)

  model.setObjective(0.0, GRB.MINIMIZE)
  return JointModel(
    backend=backend,
    model=model,
    left_weights=left_weights,
    right_weights=right_weights,
    coefficients=coefficients,
    energies=energies,
    left_decode=left_decode,
    right_decode=right_decode,
    left_values=left_values,
    right_values=right_values,
    left_carry=left_carry,
    right_carry=right_carry,
    matched_unit=matched_unit,
    matched=matched,
    witnesses=witnesses,
    witness_code_bits=witness_code_bits,
    units=units,
    left_words=left_words,
    right_words=right_words,
  )


def apply_warm_start(
    built: JointModel,
    modulus: int,
    left_basis: Sequence[int],
    right_basis: Sequence[int],
    coefficients: Sequence[int],
) -> None:
  """Install a complete verified MIP start for formulation controls."""
  left = tuple(map(int, left_basis))
  right = tuple(map(int, right_basis))
  coefficients = tuple(map(int, coefficients))
  verified, message, _zero_witnesses = verify_leaf(
    modulus, left, right, coefficients
  )
  if not verified:
    raise ValueError(f"invalid warm-start certificate: {message}")
  if len(left) != len(built.left_weights) or len(right) != len(
      built.right_weights
  ):
    raise ValueError("warm-start radix widths do not match the model")
  if tuple(sorted(left)) != left or left[0] != 1:
    raise ValueError("warm-start left radix violates model normalization")
  if tuple(sorted(right)) != right:
    raise ValueError("warm-start right radix violates model sorting")

  for variable, value in zip(built.left_weights, left):
    variable.Start = value
  for variable, value in zip(built.right_weights, right):
    variable.Start = value
  for variable, value in zip(built.coefficients, coefficients):
    variable.Start = value

  left_residues = []
  for word, bits in enumerate(built.left_words):
    total = sum(bit * weight for bit, weight in zip(bits, left))
    residue = total % modulus
    left_residues.append(residue)
    built.left_carry[word].Start = total // modulus
    built.left_values[word].Start = residue
    for candidate in range(modulus):
      built.left_decode[word, candidate].Start = int(candidate == residue)
  right_residues = []
  for word, bits in enumerate(built.right_words):
    total = sum(bit * weight for bit, weight in zip(bits, right))
    residue = total % modulus
    right_residues.append(residue)
    built.right_carry[word].Start = total // modulus
    built.right_values[word].Start = residue
    for candidate in range(modulus):
      built.right_decode[word, candidate].Start = int(candidate == residue)

  selected_semantics: set[int] = set()
  selected_rows: dict[int, tuple[int, int]] = {}
  for left_word, left_bits in enumerate(built.left_words):
    for right_word, right_bits in enumerate(built.right_words):
      energy = qubo_energy(coefficients, (*left_bits, *right_bits), ())
      built.energies[left_word, right_word].Start = energy
      left_residue = left_residues[left_word]
      right_residue = right_residues[right_word]
      valid = (
        math.gcd(left_residue, modulus) == 1
        and left_residue * right_residue % modulus == 1
      )
      built.matched[left_word, right_word].Start = int(valid)
      for unit_index, unit in enumerate(built.units):
        matched = (
          left_residue == unit
          and right_residue == pow(unit, -1, modulus)
        )
        witness = matched and energy == 0 and unit not in selected_semantics
        if built.backend == "eager":
          assert built.matched_unit is not None and built.witnesses is not None
          built.matched_unit[left_word, right_word, unit_index].Start = int(
            matched
          )
          built.witnesses[left_word, right_word, unit_index].Start = int(
            witness
          )
        if witness:
          selected_semantics.add(unit)
          selected_rows[unit] = (left_word, right_word)
  if selected_semantics != set(built.units):
    raise AssertionError("warm start failed to select every semantic zero")
  if built.backend == "compact":
    for unit_index, unit in enumerate(built.units):
      left_word, right_word = selected_rows[unit]
      bits = (*built.left_words[left_word], *built.right_words[right_word])
      for variable, bit in zip(built.witness_code_bits[unit_index], bits):
        variable.Start = bit


def solve_joint(
    modulus: int,
    left_width: int,
    right_width: int,
    *,
    timeout: float,
    threads: int,
    seed: int,
    verbose: bool = False,
    constant: int | None = None,
    backend: str = "compact",
    warm_start: tuple[
      Sequence[int], Sequence[int], Sequence[int]
    ] | None = None,
    left_language: int | None = None,
    right_language: int | None = None,
) -> dict:
  import gurobipy as gp
  from gurobipy import GRB

  started = time.monotonic()
  built = build_joint_model(
    modulus,
    left_width,
    right_width,
    timeout=timeout,
    threads=threads,
    seed=seed,
    verbose=verbose,
    constant=constant,
    backend=backend,
    left_language=left_language,
    right_language=right_language,
  )
  model = built.model
  if warm_start is not None:
    apply_warm_start(built, modulus, *warm_start)
  try:
    model.optimize()
    solver_statuses = {
      GRB.OPTIMAL: "optimal",
      GRB.INFEASIBLE: "infeasible",
      GRB.TIME_LIMIT: "timeout",
      GRB.MEM_LIMIT: "memory_limit",
      GRB.INTERRUPTED: "interrupted",
      GRB.INF_OR_UNBD: "infeasible_or_unbounded",
    }
    solver_status = solver_statuses.get(model.Status, f"gurobi_{model.Status}")
    information_width = len(built.units).bit_length()
    payload = {
      "format": "cryptoqubo.joint-maxq2-radix.v1",
      "modulus": modulus,
      "target": 1,
      "left_width": left_width,
      "right_width": right_width,
      "total_variables": left_width + right_width,
      "information_lower_bound": 2 * information_width,
      "extra_variables": (
        left_width + right_width - 2 * information_width
      ),
      "auxiliary_bits": 0,
      "coefficient_bound": COEFFICIENT_BOUND,
      "weight_domain": [1, modulus - 1],
      "constant_branch": constant,
      "backend": backend,
      "warm_started": warm_start is not None,
      "left_language": left_language,
      "right_language": right_language,
      "seed": seed,
      "threads": threads,
      "timeout_seconds": timeout,
      "solver_status": solver_status,
      "status": "unknown",
      "elapsed_seconds": time.monotonic() - started,
      "node_count": float(model.NodeCount),
      "simplex_iterations": float(model.IterCount),
      "barrier_iterations": int(model.BarIterCount),
      "model_variables": int(model.NumVars),
      "model_constraints": int(model.NumConstrs),
      "solution_count": int(model.SolCount),
      "left_basis": [],
      "right_basis": [],
      "coefficients": [],
      "zero_witnesses": [],
      "verified": False,
    }
    if model.SolCount:
      left = tuple(int(round(variable.X)) for variable in built.left_weights)
      right = tuple(int(round(variable.X)) for variable in built.right_weights)
      coefficients = tuple(
        int(round(variable.X)) for variable in built.coefficients
      )
      verified, message, zero_witnesses = verify_constrained_leaf(
        modulus, left, right, coefficients,
        left_language, right_language,
      )
      if not verified:
        raise RuntimeError(f"joint MILP incumbent failed verification: {message}")
      payload.update({
        "status": "sat",
        "left_basis": list(left),
        "right_basis": list(right),
        "coefficients": list(coefficients),
        "zero_witnesses": [
          {
            "semantic": list(semantic),
            "original": list(original),
            "auxiliary": list(auxiliary),
          }
          for semantic, original, auxiliary in zero_witnesses
        ],
        "verified": True,
        "verification_message": message,
        "max_abs_coefficient": max(map(abs, coefficients), default=0),
        "nonzero_coefficients": sum(value != 0 for value in coefficients),
        "coefficient_l1": sum(map(abs, coefficients)),
      })
    elif model.Status == GRB.INFEASIBLE:
      payload["status"] = "unsat"
    return payload
  finally:
    model.dispose()


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--left-width", type=int, required=True)
  parser.add_argument("--right-width", type=int, required=True)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--constant", type=int, choices=(1, 2))
  parser.add_argument("--left-language", type=lambda value: int(value, 0))
  parser.add_argument("--right-language", type=lambda value: int(value, 0))
  parser.add_argument(
    "--backend", choices=("compact", "eager"), default="compact"
  )
  parser.add_argument(
    "--warm-start-cache",
    action="store_true",
    help="seed a same-width verified target-one certificate from the cache",
  )
  parser.add_argument("--verbose", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if args.timeout <= 0 or args.threads < 1:
    parser.error("timeout and threads must be positive")
  try:
    warm_start = None
    if args.warm_start_cache:
      from sat_qubo.modular_cache import load_modular_cache
      entry = load_modular_cache().get((args.modulus, 1, False))
      if entry is None:
        raise ValueError("the active cache has no target-one control leaf")
      warm_start = (entry[2], entry[3], entry[6])
    payload = solve_joint(
      args.modulus,
      args.left_width,
      args.right_width,
      timeout=args.timeout,
      threads=args.threads,
      seed=args.seed,
      verbose=args.verbose,
      constant=args.constant,
      backend=args.backend,
      warm_start=warm_start,
      left_language=args.left_language,
      right_language=args.right_language,
    )
  except Exception as error:
    payload = {
      "format": "cryptoqubo.joint-maxq2-radix.v1",
      "modulus": args.modulus,
      "target": 1,
      "left_width": args.left_width,
      "right_width": args.right_width,
      "auxiliary_bits": 0,
      "coefficient_bound": COEFFICIENT_BOUND,
      "status": "error",
      "error": f"{type(error).__name__}: {error}",
    }
    atomic_json(args.output, payload)
    raise
  atomic_json(args.output, payload)
  print(json.dumps({
    "status": payload["status"],
    "solver_status": payload["solver_status"],
    "verified": payload["verified"],
    "elapsed_seconds": payload["elapsed_seconds"],
    "output": str(args.output),
  }))


if __name__ == "__main__":
  main()

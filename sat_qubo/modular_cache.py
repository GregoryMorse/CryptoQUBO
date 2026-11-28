"""Deterministic JSON storage for verified fixed-modulus QUBO certificates."""

from __future__ import annotations

import json
import itertools
import math
from pathlib import Path
from typing import Mapping, Sequence


CACHE_FORMAT = "cryptoqubo.fixed-modular-qubo-cache"
CACHE_VERSION = 1
DEFAULT_MODULAR_CACHE = (
  Path(__file__).resolve().parent / "data" / "qubo_mod_n_eq_k.json"
)
DEFAULT_MODULAR_SUMMARY = DEFAULT_MODULAR_CACHE.with_suffix(".txt")


def prime_power_factors(modulus: int) -> tuple[int, ...]:
  """Return the pairwise-coprime prime-power factors of ``modulus``."""
  if modulus < 2:
    raise ValueError("modulus must be at least two")
  remaining = int(modulus)
  factors = []
  prime = 2
  while prime * prime <= remaining:
    if remaining % prime:
      prime += 1 if prime == 2 else 2
      continue
    power = 1
    while remaining % prime == 0:
      remaining //= prime
      power *= prime
    factors.append(power)
    prime += 1 if prime == 2 else 2
  if remaining > 1:
    factors.append(remaining)
  return tuple(factors)


def is_prime_power_modulus(modulus: int) -> bool:
  """Return whether ``modulus`` is prime or a positive prime power."""
  return modulus >= 2 and len(prime_power_factors(modulus)) == 1


def atomic_prime_power_entries(entries: Mapping) -> dict:
  """Keep only atomic prime/prime-power leaves from a cache mapping.

  Moduli having two or more distinct prime factors are derived objects: their
  exact QUBOs are obtained by :func:`compose_crt_cache_entry`.  Keeping this
  filter in the storage layer prevents any cache generator from silently
  reintroducing those derived certificates into an atomic catalog.
  """
  return {
    key: entry for key, entry in entries.items()
    if is_prime_power_modulus(int(key[0]))
  }


def _zero_auxiliary_terms(coefficients, variable_count):
  expected = variable_count * (variable_count + 1) // 2 + 1
  if len(coefficients) != expected:
    raise ValueError(
      f"expected {expected} zero-auxiliary coefficients, "
      f"got {len(coefficients)}"
    )
  linear = list(map(int, coefficients[:variable_count]))
  pairs = {}
  position = variable_count
  for first in range(variable_count):
    for second in range(first + 1, variable_count):
      pairs[first, second] = int(coefficients[position])
      position += 1
  return int(coefficients[-1]), linear, pairs


def _zero_auxiliary_vector(constant, linear, pairs):
  return [
    *map(int, linear),
    *(
      int(pairs.get((first, second), 0))
      for first in range(len(linear))
      for second in range(first + 1, len(linear))
    ),
    int(constant),
  ]


def compose_crt_cache_entry(
  atomic_entries: Mapping,
  modulus: int,
  target: int = 1,
  square: bool = False,
) -> tuple:
  """Compose one exact non-prime-power entry from prime-power leaves.

  The factor QUBOs occupy disjoint variable blocks and are added.  Operand
  and square-output radices are lifted with CRT idempotents.  This preserves
  every physical coefficient; only the irrelevant constants add.  The
  current atomic catalog uses zero-auxiliary component leaves, which keeps
  the composition particularly direct.
  """
  factors = prime_power_factors(modulus)
  if len(factors) < 2:
    raise ValueError("CRT composition requires at least two coprime factors")

  components = []
  for factor in factors:
    if square:
      key = (factor, -1, True)
      entry = atomic_entries.get(key)
      unit = 1
    else:
      residue = int(target) % factor
      if residue == 0:
        normalized, unit = 0, 1
      else:
        normalized = math.gcd(factor, residue)
        unit = residue // normalized
      key = (factor, normalized, False)
      entry = atomic_entries.get(key)
    if entry is None:
      raise KeyError(
        f"missing atomic CRT component {key} for modulus {modulus}"
      )
    if entry[7]:
      raise ValueError("CRT composition currently requires zero auxiliaries")
    left_basis = tuple(map(int, entry[2]))
    right_basis = tuple(map(int, entry[3]))
    output_basis = tuple(map(int, entry[4]))
    if not square and unit != 1:
      right_basis = tuple(
        (unit * weight) % factor or factor for weight in right_basis
      )
    components.append((factor, entry, left_basis, right_basis, output_basis))

  first_widths = [len(component[2]) for component in components]
  second_widths = [
    len(component[4] if square else component[3])
    for component in components
  ]
  first_offsets = []
  second_offsets = []
  running = 0
  for width in first_widths:
    first_offsets.append(running)
    running += width
  total_first = running
  running = 0
  for width in second_widths:
    second_offsets.append(running)
    running += width
  total_second = running
  variable_count = total_first + total_second

  first_basis = []
  second_basis = []
  constant = 0
  linear = [0] * variable_count
  pairs = {}
  for block, (factor, entry, local_first, local_right, local_output) in enumerate(
    components
  ):
    cofactor = modulus // factor
    idempotent = cofactor * pow(cofactor, -1, factor) % modulus
    local_second = local_output if square else local_right
    first_basis.extend(idempotent * weight % modulus for weight in local_first)
    second_basis.extend(idempotent * weight % modulus for weight in local_second)
    local_count = len(local_first) + len(local_second)
    local_constant, local_linear, local_pairs = _zero_auxiliary_terms(
      entry[6], local_count,
    )
    mapping = [
      *(first_offsets[block] + index for index in range(len(local_first))),
      *(
        total_first + second_offsets[block] + index
        for index in range(len(local_second))
      ),
    ]
    constant += local_constant
    for local, global_index in enumerate(mapping):
      linear[global_index] += local_linear[local]
    for (first, second), value in local_pairs.items():
      global_pair = tuple(sorted((mapping[first], mapping[second])))
      pairs[global_pair] = pairs.get(global_pair, 0) + value

  minterms = []
  for local_rows in itertools.product(*(component[1][5] for component in components)):
    first_raw = 0
    second_raw = 0
    for block, row in enumerate(local_rows):
      first_raw |= int(row[0]) << first_offsets[block]
      local_second_raw = int(row[2] if square else row[1])
      second_raw |= local_second_raw << second_offsets[block]
    minterms.append(
      (first_raw, 0, second_raw) if square
      else (first_raw, second_raw, 0)
    )

  coefficients = _zero_auxiliary_vector(constant, linear, pairs)
  if square:
    return (
      total_first, 0, tuple(first_basis), (), tuple(second_basis),
      tuple(minterms), coefficients, [],
    )
  return (
    total_first, total_second, tuple(first_basis), tuple(second_basis), (),
    tuple(minterms), coefficients, [],
  )


def _entry_record(key: tuple[int, int, bool], entry: Sequence) -> dict:
  modulus, target, square = key
  if len(entry) != 8:
    raise ValueError(f"cache entry {key} must contain eight fields")
  (
    left_bits,
    right_bits,
    left_basis,
    right_basis,
    output_basis,
    zero_minterms,
    coefficients,
    auxiliary_one_sets,
  ) = entry
  return {
    "modulus": int(modulus),
    "relation": "square" if square else "fixed_product",
    "target": None if target == -1 else int(target),
    "left_bits": int(left_bits),
    "right_bits": int(right_bits),
    "left_basis": list(left_basis),
    "right_basis": list(right_basis),
    "output_basis": list(output_basis),
    "zero_minterms": [list(row) for row in zero_minterms],
    "coefficients": list(coefficients),
    "auxiliary_one_sets": [
      [list(row) for row in sorted(rows)]
      for rows in auxiliary_one_sets
    ],
  }


def _record_entry(record: Mapping) -> tuple[tuple[int, int, bool], tuple]:
  required = {
    "modulus",
    "relation",
    "target",
    "left_bits",
    "right_bits",
    "left_basis",
    "right_basis",
    "output_basis",
    "zero_minterms",
    "coefficients",
    "auxiliary_one_sets",
  }
  missing = required - set(record)
  if missing:
    raise ValueError(f"cache record is missing fields: {sorted(missing)}")
  relation = record["relation"]
  if relation not in {"fixed_product", "square"}:
    raise ValueError(f"unknown modular relation {relation!r}")
  target = record["target"]
  square = relation == "square"
  if square:
    if target is not None:
      raise ValueError("square relations must have a null target")
    key_target = -1
  else:
    if not isinstance(target, int):
      raise ValueError("fixed-product relations require an integer target")
    key_target = target
  key = (int(record["modulus"]), key_target, square)
  entry = (
    int(record["left_bits"]),
    int(record["right_bits"]),
    tuple(record["left_basis"]),
    tuple(record["right_basis"]),
    tuple(record["output_basis"]),
    tuple(tuple(row) for row in record["zero_minterms"]),
    list(record["coefficients"]),
    [
      {tuple(row) for row in rows}
      for rows in record["auxiliary_one_sets"]
    ],
  )
  return key, entry


def modular_cache_payload(entries: Mapping) -> dict:
  """Return the versioned, deterministic JSON representation."""
  return {
    "format": CACHE_FORMAT,
    "version": CACHE_VERSION,
    "description": (
      "Verified compact QUBO certificates for fixed modular products and "
      "modular squares. Null target denotes a variable-output square relation."
    ),
    "entries": [
      _entry_record(key, entries[key]) for key in sorted(entries)
    ],
  }


def _compact_basis(basis: Sequence[int]) -> str:
  return "(" + ",".join(str(int(weight)) for weight in basis) + ")"


def modular_cache_summary(
  entries: Mapping,
  *,
  source_name: str = "qubo_mod_n_eq_k.json",
) -> str:
  """Return a compact, deterministic, human-readable cache inventory."""
  fixed_count = sum(not key[2] for key in entries)
  square_count = len(entries) - fixed_count
  lines = [
    "# CryptoQUBO zero-offset fixed-modulus QUBO catalog (generated; do not edit)",
    f"# Source of truth: {source_name}",
    (
      "# Scope: x=sum(L_i*x_i), y=sum(R_i*y_i). Affine-offset dyadic "
      "leaves are stored separately."
    ),
    (
      "# Preferred dyadic affine catalog: "
      "qubo_mod_n_eq_k_affine_dyadic_maxQ2.json (1024: 24 vars, max|Q|=2)."
    ),
    (
      f"# entries={len(entries)} fixed_product={fixed_count} "
      f"square={square_count}"
    ),
    "# fixed: n k L/R radix; square: n square X/Y radix",
    "# vars counts radix coordinates; total_vars (shown when aux>0) includes auxiliaries",
  ]
  for key in sorted(entries):
    modulus, target, square = key
    entry = entries[key]
    left_bits, right_bits = int(entry[0]), int(entry[1])
    left_basis, right_basis, output_basis = entry[2:5]
    auxiliary_count = len(entry[7])
    max_coefficient = max((abs(int(value)) for value in entry[6]), default=0)
    if square:
      relation = (
        f"n={modulus} square "
        f"X={_compact_basis(left_basis)} "
        f"Y={_compact_basis(output_basis)}"
      )
      original_variables = left_bits + len(output_basis)
    else:
      right = (
        "R=L"
        if tuple(left_basis) == tuple(right_basis)
        else f"R={_compact_basis(right_basis)}"
      )
      relation = (
        f"n={modulus} k={target} "
        f"L={_compact_basis(left_basis)} {right}"
      )
      original_variables = left_bits + right_bits
    lines.append(
      f"{relation} vars={original_variables} aux={auxiliary_count} "
      f"max|Q|={max_coefficient}"
      + (f" total_vars={original_variables + auxiliary_count}" if auxiliary_count else "")
    )
  return "\n".join(lines) + "\n"


def load_modular_cache(
    path: Path | str = DEFAULT_MODULAR_CACHE,
    *,
    missing_ok: bool = False,
) -> dict:
  """Load JSON records into the legacy in-memory tuple representation."""
  path = Path(path)
  if not path.exists():
    if missing_ok:
      return {}
    raise FileNotFoundError(path)
  payload = json.loads(path.read_text(encoding="utf-8"))
  if payload.get("format") != CACHE_FORMAT:
    raise ValueError(f"{path} is not a CryptoQUBO modular cache")
  if payload.get("version") != CACHE_VERSION:
    raise ValueError(
      f"unsupported modular cache version {payload.get('version')!r}"
    )
  records = payload.get("entries")
  if not isinstance(records, list):
    raise ValueError("modular cache entries must be a list")
  entries = {}
  for record in records:
    key, entry = _record_entry(record)
    if key in entries:
      raise ValueError(f"duplicate modular cache key {key}")
    entries[key] = entry
  return entries


def save_modular_cache(
    path: Path | str,
    entries: Mapping,
) -> None:
  """Atomically write stable JSON and its compact text inventory."""
  path = Path(path)
  path.parent.mkdir(parents=True, exist_ok=True)
  payload = modular_cache_payload(entries)
  temporary = path.with_suffix(path.suffix + ".tmp")
  summary_path = path.with_suffix(".txt")
  summary_temporary = summary_path.with_suffix(summary_path.suffix + ".tmp")
  # Pin newlines so a catalog regenerated on Windows is byte-for-byte
  # identical to one produced by the Linux research server.
  with temporary.open("w", encoding="utf-8", newline="\n") as stream:
    stream.write(json.dumps(payload, indent=2, ensure_ascii=False) + "\n")
  with summary_temporary.open(
    "w", encoding="utf-8", newline="\n"
  ) as stream:
    stream.write(modular_cache_summary(entries, source_name=path.name))
  temporary.replace(path)
  summary_temporary.replace(summary_path)


def _subset_representatives(weights: Sequence[int]) -> dict[int, tuple[int, ...]]:
  representatives = {0: ()}
  for weight in map(int, weights):
    previous = tuple(representatives.items())
    representatives = {
      value: bits + (0,) for value, bits in previous
    }
    for value, bits in previous:
      representatives.setdefault(value + weight, bits + (1,))
  return representatives


def _pair_position(variable_count: int, first: int, second: int) -> int:
  if not 0 <= first < second < variable_count:
    raise ValueError("QUBO pair indices are out of order")
  before = first * (2 * variable_count - first - 1) // 2
  return 1 + variable_count + before + second - first - 1


def modular_leaf_cache_entry(payload: Mapping) -> tuple[tuple, tuple]:
  """Convert an exact quotient/four-color leaf into the legacy cache tuple.

  The compiler stores coefficients as ``constant, linear, lexicographic
  pairs``.  The factoring adapter uses ``input linear, input pairs,
  auxiliary-major cross terms, auxiliary linear, auxiliary pairs, constant``.
  This function is a pure coefficient permutation; no QUBO is re-solved.

  Only satisfying-row auxiliary witnesses are retained.  Values elsewhere are
  irrelevant because an exact exposure is positive for every auxiliary word
  on an invalid input, while the factoring witness builder only needs a known
  zero assignment for valid factor residues.
  """
  from compiler.modular_quotient_leaf import (
    verify_modular_quotient_leaf_certificate,
  )

  valid, message = verify_modular_quotient_leaf_certificate(payload)
  if not valid:
    raise ValueError(f"modular leaf is not exact: {message}")
  witness = str(payload.get("witness"))
  if witness not in {"quotient", "four_color"}:
    raise ValueError(
      "cache conversion currently supports quotient and four_color leaves"
    )
  modulus = int(payload["modulus"])
  target = int(payload["target"]) % modulus
  residue_weights = tuple(map(int, payload["residue_weights"]))
  quotient_weights = tuple(map(int, payload["quotient_weights"]))
  width = len(residue_weights)
  result = payload["result"]
  input_count = int(result["input_count"])
  auxiliary_count = int(result["auxiliary_count"])
  if input_count != 2 * width:
    raise ValueError("leaf input width is not two residue words")

  coefficients = tuple(map(int, result["coefficients"]))
  variable_count = input_count + auxiliary_count
  expected = 1 + variable_count + variable_count * (variable_count - 1) // 2
  if len(coefficients) != expected:
    raise ValueError("leaf coefficient vector has the wrong dimension")

  legacy = list(coefficients[1:1 + input_count])
  legacy.extend(
    coefficients[_pair_position(variable_count, first, second)]
    for first in range(input_count)
    for second in range(first + 1, input_count)
  )
  legacy.extend(
    coefficients[_pair_position(variable_count, first, input_count + aux)]
    for aux in range(auxiliary_count)
    for first in range(input_count)
  )
  legacy.extend(
    coefficients[1 + input_count + aux]
    for aux in range(auxiliary_count)
  )
  legacy.extend(
    coefficients[_pair_position(
      variable_count, input_count + first, input_count + second
    )]
    for first in range(auxiliary_count)
    for second in range(first + 1, auxiliary_count)
  )
  legacy.append(coefficients[0])

  residue_words = _subset_representatives(residue_weights)
  quotient_words = _subset_representatives(quotient_weights)
  if any(value not in residue_words for value in range(modulus)):
    raise ValueError("residue radix does not cover every canonical residue")
  colors = {
    (int(first), int(second)): int(color)
    for first, second, color in payload.get("color_witnesses", ())
  }
  state_width = int(payload.get("state_bits", 0)) if witness == "four_color" else 0
  minterms = []
  one_sets = [set() for _ in range(auxiliary_count)]

  def raw(bits: Sequence[int]) -> int:
    return sum(int(bit) << index for index, bit in enumerate(bits))

  # A nonzero target over a prime has one valid right residue per nonzero left
  # residue.  Retain the generic loop so the converter also behaves correctly
  # for the small composite controls already used by the test suite.
  for first in range(modulus):
    for second in range(modulus):
      if first * second % modulus != target:
        continue
      left_bits = residue_words[first]
      right_bits = residue_words[second]
      quotient = (first * second - target) // modulus
      if quotient not in quotient_words:
        raise ValueError("quotient radix does not cover a valid witness")
      auxiliary = quotient_words[quotient]
      if witness == "four_color":
        color = colors.get((first, second))
        if color is None:
          raise ValueError("four-color leaf omits a valid-row state witness")
        auxiliary += tuple(
          (color >> (state_width - 1 - index)) & 1
          for index in range(state_width)
        )
      if len(auxiliary) != auxiliary_count:
        raise ValueError("reconstructed auxiliary witness has wrong width")
      left_raw, right_raw = raw(left_bits), raw(right_bits)
      minterms.append((left_raw, right_raw, 0))
      for index, bit in enumerate(auxiliary):
        if bit:
          one_sets[index].add((left_raw, right_raw))

  key = (modulus, target, False)
  entry = (
    width,
    width,
    residue_weights,
    residue_weights,
    (),
    tuple(minterms),
    legacy,
    one_sets,
  )
  return key, entry


__all__ = [
  "CACHE_FORMAT",
  "CACHE_VERSION",
  "DEFAULT_MODULAR_CACHE",
  "DEFAULT_MODULAR_SUMMARY",
  "atomic_prime_power_entries",
  "compose_crt_cache_entry",
  "is_prime_power_modulus",
  "load_modular_cache",
  "modular_cache_payload",
  "modular_cache_summary",
  "modular_leaf_cache_entry",
  "prime_power_factors",
  "save_modular_cache",
]

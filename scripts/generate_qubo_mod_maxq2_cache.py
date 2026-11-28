#!/usr/bin/env python3
"""Generate the best-known zero-auxiliary max-Q=2 unit-leaf catalog.

This catalog deliberately uses a different objective from the production
modular cache.  It first imposes ``max(abs(Q)) <= 2`` and zero auxiliaries,
then minimizes total radix variables, max-Q, radix asymmetry, support, and
L1 norm.  The
result is a structural/annealer-oriented catalog rather than a replacement
for the variable-first production cache.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path
import sys
from functools import lru_cache
from typing import Iterable, Mapping, Sequence


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import (
  atomic_prime_power_entries,
  CACHE_FORMAT,
  CACHE_VERSION,
  DEFAULT_MODULAR_CACHE,
  load_modular_cache,
  modular_cache_payload,
)
from sat_qubo.modular_qubo import (
  direct_power_of_two_unit_product_qubo_q2,
  direct_power_of_two_wrapped_affine_unit_product_qubo,
  ExistentialModularMultiplicationProblem,
  qubo_energy,
  verify_existential_modular_multiplication_qubo,
)
from scripts.generate_qubo_mod_cache import cache_entry
from sat_qubo.ternary_radix_qubo import direct_power_three_wrapped_affine_unit_product_qubo_q2


DEFAULT_RESEARCH_ROOT = ROOT / "research_results" / "fixed_modular_qubo"
DEFAULT_OUTPUT = (
  ROOT / "sat_qubo" / "data" / "qubo_mod_n_eq_k_maxQ2.json"
)

# Finite counted-port certificates, not an all-width compiler. Their exact
# source/core/high-orbit/COPY/offset proofs are replayed before admission.
REGISTERED_COUNTED_PROOFS = {
  1024: ('research_results/compact_campaign_20261001/round398/sparse1024.json',
         '1c07f3ece1a7175d1ec05a3a1c8cf74a0730bdc8c705320616c77ac1ef53f117'),
  2048: ('research_results/compact_campaign_20261001/round411/two_hop2048.json',
         '39b9ebbff3bfdd3202cf513ab88ed4a12d4f4726151cc9435af3d983eef43955'),
}


@lru_cache(maxsize=2)
def replay_registered_counted_proof(modulus):
  relative, expected_sha = REGISTERED_COUNTED_PROOFS[modulus]
  path = ROOT / relative
  if hashlib.sha256(path.read_bytes()).hexdigest() != expected_sha:
    raise ValueError('registered counted-proof source hash changed')
  from scripts.audit_routed_copy_progress import replay
  _data, _physical, entry, audit = replay(path.resolve())
  if (entry[7] or max(map(abs, entry[6])) > 2
      or not audit['independent_integer_certificate_verified']):
    raise ValueError('registered finite proof does not establish strict maxQ2')
  return entry

# Complete exact censuses within this catalog's own contract.  A bound of 11
# for p=23 means every aux-free max-|Q|<=2 unit-covering radix pair having at
# most ten variables is infeasible.  The archived 269,412-pair census is the
# independently inspectable proof artifact.
COMPUTATIONAL_VARIABLE_LOWER_BOUNDS = {
  23: {
    "minimum_variables": 11,
    "status": "complete-solver-certified-smaller-width-census",
    "canonical_pairs": 269_412,
    "source": (
      "research_results/maxq2_tournament/"
      "server_p23_benders_20260812c/full_5x5"
    ),
  },
}


def prime_power(n: int) -> tuple[int, int] | None:
  """Return ``(prime, exponent)`` exactly when n is a prime power."""
  if n < 2:
    return None
  divisor = next(
    (candidate for candidate in range(2, math.isqrt(n) + 1)
     if n % candidate == 0),
    None,
  )
  if divisor is None:
    return n, 1
  # The first divisor is necessarily prime.
  exponent = 0
  remainder = n
  while remainder % divisor == 0:
    exponent += 1
    remainder //= divisor
  return (divisor, exponent) if remainder == 1 else None


def subset_residues(modulus: int, basis: Sequence[int]) -> set[int]:
  residues = {0}
  for weight in map(int, basis):
    residues |= {(value + weight) % modulus for value in tuple(residues)}
  return residues


def unit_residues(modulus: int) -> set[int]:
  """Residues that can occur in a solution of xy=1 modulo modulus."""
  return {
    residue for residue in range(modulus)
    if math.gcd(residue, modulus) == 1
  }


def unit_leaf_information_bound(modulus: int) -> int:
  """Two-side bit bound for all units plus the unavoidable zero word."""
  # A zero-offset subset-sum radix always maps its all-zero word to residue
  # zero.  It must additionally represent every unit, so each side needs at
  # least ceil(log2(phi(n) + 1)) = phi(n).bit_length() coordinates.
  return 2 * len(unit_residues(modulus)).bit_length()


def candidate_score(candidate: Mapping) -> tuple:
  coefficients = tuple(map(int, candidate["coefficients"]))
  left = tuple(map(int, candidate["left_basis"]))
  right = tuple(map(int, candidate["right_basis"]))
  magnitudes = tuple(map(abs, coefficients))
  return (
    len(left) + len(right),
    max(magnitudes, default=0),
    int(tuple(sorted(left)) != tuple(sorted(right))),
    sum(value != 0 for value in coefficients),
    sum(magnitudes),
    max(len(left), len(right)),
    left,
    right,
    str(candidate["source"]),
  )


def _candidate(
    modulus: int,
    target: int,
    left_basis: Iterable[int],
    right_basis: Iterable[int],
    coefficients: Iterable[int],
    source: str,
) -> dict | None:
  """Canonicalize a unit target to k=1 without changing the raw QUBO."""
  coefficients = tuple(coefficients)
  left_basis,right_basis = tuple(left_basis),tuple(right_basis)
  if (int(modulus) != modulus or int(target) != target
      or any(int(value) != value for value in (*coefficients,*left_basis,*right_basis))):
    return None
  modulus = int(modulus)
  if modulus < 2:
    return None
  target = int(target) % modulus
  coefficients = tuple(map(int, coefficients))
  if math.gcd(target, modulus) != 1 or not coefficients:
    return None
  if max(map(abs, coefficients), default=0) > 2:
    return None
  inverse = pow(target, -1, modulus)
  left = tuple(map(int, left_basis))
  right = tuple(
    (inverse * int(weight)) % modulus or modulus
    for weight in right_basis
  )
  return {
    "modulus": modulus,
    "target": 1,
    "left_basis": left,
    "right_basis": right,
    "coefficients": coefficients,
    "source": source,
  }


def collect_candidates(
    active_cache: Path = DEFAULT_MODULAR_CACHE,
    research_root: Path = DEFAULT_RESEARCH_ROOT,
    candidate_paths: Sequence[Path] = (),
) -> dict[int, list[dict]]:
  """Collect cheap candidate metadata; exact verification happens later."""
  grouped: dict[int, list[dict]] = {}

  for modulus, (relative, expected_sha) in REGISTERED_COUNTED_PROOFS.items():
    path=ROOT/relative
    if not path.exists():continue
    if hashlib.sha256(path.read_bytes()).hexdigest()!=expected_sha:
      raise ValueError('registered counted-proof source hash changed')
    record=json.loads(path.read_text())['best_certificate']
    candidate=_candidate(modulus,1,record['left_basis'],record['right_basis'],
        record['coefficients'],relative)
    if candidate is None:raise ValueError('registered finite candidate violates maxQ2 metadata')
    grouped.setdefault(modulus,[]).append(candidate)

  # Large dyadic leaves have a scalable algebraic certificate: the public
  # compiler composes exhaustively checked nonnegative fixed/copy/AND/
  # majority tiles and emits exact symbolic unit witnesses.  Include the
  # first post-catalog width directly instead of asking the generic importer
  # to enumerate its 2**22 raw assignments. The finite trace-sector compiler
  # audits its smaller source cube and proves the COPY/offset lift exactly.
  dyadic_problem, dyadic_encoding = (
    direct_power_of_two_unit_product_qubo_q2(9)
  )
  dyadic_candidate = _candidate(
    dyadic_problem.modulus,
    dyadic_problem.target,
    dyadic_problem.left_basis,
    dyadic_problem.right_basis,
    dyadic_encoding.coefficients,
    "solver-free:direct_power_of_two_unit_product_qubo_q2(9)",
  )
  if dyadic_candidate is None:
    raise AssertionError("the solver-free modulus-512 leaf is not max-Q=2")
  dyadic_candidate["verification_method"] = (
    "solver-free-dyadic-tile-composition"
  )
  grouped.setdefault(dyadic_problem.modulus, []).append(dyadic_candidate)

  split_problem, split_encoding = direct_power_of_two_unit_product_qubo_q2(10)
  split_candidate = _candidate(1024, 1, split_problem.left_basis,
      split_problem.right_basis, split_encoding.coefficients,
      'solver-free:direct_power_of_two_unit_product_qubo_q2(10)')
  if split_candidate is None:
    raise AssertionError('finite1024 split-product leaf exceeded literal maxQ2')
  split_candidate['verification_method'] = 'solver-free-dyadic-tile-composition'
  grouped.setdefault(1024, []).append(split_candidate)

  # Finite r=8 affine wrapper has literal maxQ2 and one fewer nnz than the
  # earlier two-fixed-port source. Larger wrappers have constant3 and do NOT
  # belong to this strict literal-maxQ2 catalog, despite programmable maxQ2.
  wrapped_problem,wrapped_encoding=direct_power_of_two_wrapped_affine_unit_product_qubo(8)
  wrapped=_candidate(256,1,wrapped_problem.left_basis,wrapped_problem.right_basis,
      wrapped_encoding.coefficients,'solver-free:direct_power_of_two_wrapped_affine_unit_product_qubo(8)')
  if wrapped is None:
    raise AssertionError('finite r8 affine wrapper is not literal maxQ2')
  wrapped['verification_method']='finite-affine-two-port-composition'
  grouped.setdefault(256,[]).append(wrapped)

  ternary_problem,ternary_encoding=direct_power_three_wrapped_affine_unit_product_qubo_q2(4)
  ternary=_candidate(81,1,ternary_problem.left_basis,ternary_problem.right_basis,
      ternary_encoding.coefficients,'solver-free:direct_power_three_wrapped_affine_unit_product_qubo_q2(4)')
  if ternary is None:raise AssertionError('finite ternary81 wrapper is not literal maxQ2')
  ternary['verification_method']='finite-ternary-gauge-two-port-composition'
  grouped.setdefault(81,[]).append(ternary)

  for (modulus, target, square), entry in load_modular_cache(active_cache).items():
    if square or len(entry[7]) != 0:
      continue
    candidate = _candidate(
      modulus, target, entry[2], entry[3], entry[6], "active-cache"
    )
    if candidate is not None:
      grouped.setdefault(modulus, []).append(candidate)

  if research_root.exists():
    for path in sorted(research_root.rglob("*.jsonl")):
      try:
        lines = path.read_text(encoding="utf-8").splitlines()
      except (OSError, UnicodeError):
        continue
      source = path.relative_to(ROOT).as_posix()
      for line_number, line in enumerate(lines, start=1):
        if not line.strip():
          continue
        try:
          record = json.loads(line)
          if (
              record.get("status", "sat") != "sat"
              or record.get("mode") != "product"
              or int(record.get("auxiliary_bits", 0)) != 0
              or record.get("left_offset", 0) or record.get("right_offset", 0)
              or not record.get("coefficients")
          ):
            continue
          modulus = int(record["modulus"])
          candidate = _candidate(
            modulus,
            int(record["target"]),
            record["left_basis"],
            record["right_basis"],
            record["coefficients"],
            f"{source}:{line_number}",
          )
        except (KeyError, TypeError, ValueError, json.JSONDecodeError):
          continue
        if candidate is not None:
          grouped.setdefault(modulus, []).append(candidate)

  # Standalone exact certificates (including promoted append-gap tree nodes)
  # live in a deliberately small authoritative directory.  This avoids both
  # losing promotions on regeneration and crawling every aggregate/checkpoint
  # JSON in the much larger research tree.
  standalone_root = research_root / "standalone_verified"
  standalone_paths = (
    tuple(sorted(standalone_root.rglob("*.json")))
    if standalone_root.exists() else ()
  )

  # Ad-hoc standalone exact certificates are also accepted explicitly. This
  # keeps one-off generation deterministic without broad JSON discovery.
  for path in (*standalone_paths, *map(Path, candidate_paths)):
    try:
      record = json.loads(path.read_text(encoding="utf-8"))
      if (
          record.get("status", "sat") != "sat"
          or record.get("mode", "product") != "product"
          or int(record.get("auxiliary_bits", 0)) != 0
          or record.get("left_offset", 0) or record.get("right_offset", 0)
          or not record.get("coefficients")
          or any(int(value) != value for value in record["coefficients"])
      ):
        continue
      modulus = int(record["modulus"])
      candidate = _candidate(
        modulus, int(record.get("target", 1)),
        record["left_basis"], record["right_basis"],
        record["coefficients"],
        str(record.get("source", path.as_posix())) if path in standalone_paths else path.as_posix(),
      )
    except (KeyError, TypeError, ValueError, OSError, json.JSONDecodeError):
      continue
    if candidate is not None:
      grouped.setdefault(modulus, []).append(candidate)
  return grouped


def verify_candidate(candidate: Mapping) -> tuple:
  modulus = int(candidate["modulus"])
  if any(int(value)!=value for name in ('left_basis','right_basis','coefficients') for value in candidate[name]):
    raise ValueError('exact integer radices and coefficients required')
  left = tuple(map(int, candidate["left_basis"]))
  right = tuple(map(int, candidate["right_basis"]))
  coefficients = tuple(map(int, candidate["coefficients"]))
  if max(map(abs,coefficients),default=0)>2:
    raise ValueError('strict catalog requires literal max|Q|<=2')
  if modulus in REGISTERED_COUNTED_PROOFS:
    relative,_sha=REGISTERED_COUNTED_PROOFS[modulus]
    path=ROOT/relative
    if path.exists():
      known=json.loads(path.read_text())['best_certificate']
      if (left==tuple(known['left_basis']) and right==tuple(known['right_basis'])
          and coefficients==tuple(known['coefficients'])):
        return replay_registered_counted_proof(modulus)
  required = unit_residues(modulus)
  if candidate.get('verification_method')=='finite-ternary-gauge-two-port-composition':
    expected_problem,expected_encoding=direct_power_three_wrapped_affine_unit_product_qubo_q2(4)
    if (modulus!=81 or left!=expected_problem.left_basis or right!=expected_problem.right_basis
        or coefficients!=expected_encoding.coefficients):
      raise ValueError('finite ternary wrapper certificate does not reproduce exactly')
  if modulus==256:
    expected_problem,expected_encoding=direct_power_of_two_wrapped_affine_unit_product_qubo(8)
    if (left==expected_problem.left_basis and right==expected_problem.right_basis
        and coefficients==expected_encoding.coefficients):
      return cache_entry(expected_problem,coefficients,expected_encoding.zero_witnesses)
  if modulus in (512, 1024):
    # An identical active-cache candidate can win deduplication over the
    # compiler-labelled one. Recognize the exact reproduced object, never a
    # supplied trust flag, so regeneration retains the compact certificate.
    expected_problem,expected_encoding=direct_power_of_two_unit_product_qubo_q2(modulus.bit_length()-1)
    if (left==expected_problem.left_basis and right==expected_problem.right_basis
        and coefficients==expected_encoding.coefficients):
      return cache_entry(expected_problem,coefficients,expected_encoding.zero_witnesses)
  if candidate.get('verification_method')=='finite-affine-two-port-composition':
    raise ValueError('finite affine wrapper certificate does not reproduce exactly')
  if not required <= subset_residues(modulus, left):
    raise ValueError("left radix does not cover every unit residue")
  if not required <= subset_residues(modulus, right):
    raise ValueError("right radix does not cover every unit residue")

  if candidate.get("verification_method") == (
      "solver-free-dyadic-tile-composition"
  ):
    if modulus <= 0 or modulus & (modulus - 1):
      raise ValueError("dyadic tile certificate requires a power of two")
    exponent = modulus.bit_length() - 1
    expected_problem, expected_encoding = (
      direct_power_of_two_unit_product_qubo_q2(exponent)
    )
    if (
        left != expected_problem.left_basis
        or right != expected_problem.right_basis
        or coefficients != expected_encoding.coefficients
        or expected_encoding.nsubs != 0
        or max(map(abs, coefficients[:-1]), default=0) > 2
        or len(expected_encoding.zero_witnesses) != len(required)
    ):
      raise ValueError("solver-free dyadic certificate does not reproduce")
    return cache_entry(
      expected_problem,
      coefficients,
      expected_encoding.zero_witnesses,
    )

  if len(left)+len(right)>20:
    if len(left)+len(right)>22 or modulus>256:
      raise ValueError('streamed full-cube maxQ2 audit is capped at22 variables and modulus256')
    from scripts.promote_streaming_leaf import verified_streaming_entry
    _key,entry,_audit=verified_streaming_entry(dict(candidate,status='sat',mode='product',
        auxiliary_bits=0,left_offset=0,right_offset=0))
    return entry

  problem = ExistentialModularMultiplicationProblem(
    modulus, 1, left, right, _coverage_proved=True
  )
  verified, message, _witnesses = (
    verify_existential_modular_multiplication_qubo(
      problem, coefficients, 0
    )
  )
  if not verified:
    raise ValueError(message)
  # Preserve the production cache's stronger contract: list every raw zero,
  # not merely one representative of each semantic inverse pair.
  witnesses = tuple(
    (problem.residues(original), original, ())
    for original in itertools.product((0, 1), repeat=problem.n)
    if qubo_energy(coefficients, original, ()) == 0
  )
  return cache_entry(problem, coefficients, witnesses)


def select_entries(
    active_cache: Path = DEFAULT_MODULAR_CACHE,
    research_root: Path = DEFAULT_RESEARCH_ROOT,
    candidate_paths: Sequence[Path] = (),
    retained_entries: Mapping | None = None,
) -> tuple[dict, dict]:
  entries = {}
  provenance = {}
  failures = {}
  grouped=collect_candidates(active_cache,research_root,candidate_paths)
  for (modulus,target,square),entry in (retained_entries or {}).items():
    if target!=1 or square or entry[7]:raise ValueError('invalid retained strict-catalog scope')
    candidate=_candidate(modulus,1,entry[2],entry[3],entry[6],'retained-catalog-candidate')
    if candidate is None:raise ValueError('retained strict entry violates its coefficient contract')
    grouped.setdefault(modulus,[]).append(candidate)
  for modulus, candidates in sorted(grouped.items()):
    # Duplicate scans are common. Avoid re-verifying byte-identical objects.
    unique = {}
    for candidate in candidates:
      identity = (
        tuple(candidate["left_basis"]), tuple(candidate["right_basis"]),
        tuple(candidate["coefficients"]),
      )
      incumbent = unique.get(identity)
      if incumbent is None or candidate_score(candidate) < candidate_score(
          incumbent
      ):
        unique[identity] = candidate
    errors = []
    for candidate in sorted(unique.values(), key=candidate_score):
      try:
        entry = verify_candidate(candidate)
      except ValueError as error:
        errors.append(f"{candidate['source']}: {error}")
        continue
      entries[(modulus, 1, False)] = entry
      provenance[(modulus, 1, False)] = str(candidate["source"])
      break
    if errors and (modulus, 1, False) not in entries:
      failures[modulus] = errors
  if failures:
    raise ValueError(f"no verified max-Q=2 candidate: {failures}")
  entries = atomic_prime_power_entries(entries)
  provenance = {key: provenance[key] for key in entries}
  for key,old in (retained_entries or {}).items():
    if key not in entries or candidate_score(dict(modulus=key[0],left_basis=entries[key][2],right_basis=entries[key][3],coefficients=entries[key][6],source=''))>candidate_score(dict(modulus=key[0],left_basis=old[2],right_basis=old[3],coefficients=old[6],source='')):
      raise ValueError('regeneration would lose or degrade an incumbent strict certificate; no output written')
  return entries, provenance


def production_prime_power_frontier(
    active_cache: Path = DEFAULT_MODULAR_CACHE,
) -> dict[int, tuple]:
  return {
    modulus: entry
    for (modulus, target, square), entry in load_modular_cache(
      active_cache
    ).items()
    if not square and target == 1 and prime_power(modulus) is not None
  }


def render_text(
    entries: Mapping,
    provenance: Mapping,
    production_frontier: Mapping[int, tuple],
) -> str:
  covered = {key[0] for key in entries}
  missing = sorted(set(production_frontier) - covered)
  rows = [
    "# CryptoQUBO zero-auxiliary max|Q|<=2 unit-leaf catalog (generated)",
    "# Scope: atomic fixed products xy=1 mod prime powers.",
    "# Priority after the hard max|Q|<=2/aux=0 constraints:",
    "# (total_variables,maxQ,asymmetric_radices,nnz,L1,max_side_width,radices).",
    "# Status is best-verified-observed, not a minimum-width proof unless a",
    "# complete census of every smaller width is supplied separately.",
    f"# entries={len(entries)} production_relations={len(production_frontier)} "
    f"missing={len(missing)}",
  ]
  for key in sorted(entries):
    modulus, target, _square = key
    entry = entries[key]
    prime, exponent = prime_power(modulus) or (0, 0)
    coefficients = tuple(map(int, entry[6]))
    variables = int(entry[0]) + int(entry[1])
    lower_bound = unit_leaf_information_bound(modulus)
    right = (
      "R=L" if tuple(entry[2]) == tuple(entry[3])
      else "R=(" + ",".join(map(str, entry[3])) + ")"
    )
    if prime == 0:
      kind = "composite"
    else:
      kind = "prime" if exponent == 1 else f"prime-power={prime}^{exponent}"
    rows.append(
      f"n={modulus} k={target} {kind} "
      f"L=({','.join(map(str, entry[2]))}) {right} "
      f"vars={variables} extra={variables - lower_bound} aux=0 "
      f"max|Q|={max(map(abs, coefficients), default=0)} "
      f"nnz={sum(value != 0 for value in coefficients)} "
      f"L1={sum(map(abs, coefficients))} "
      f"status=best-verified-observed source={provenance[key]}"
    )
  if missing:
    rows.extend([
      "# Missing maxQ2 leaves among k=1 prime powers in the production catalog:",
    ])
  for modulus in missing:
    entry = production_frontier[modulus]
    prime, exponent = prime_power(modulus) or (0, 0)
    kind = "prime" if exponent == 1 else f"prime-power={prime}^{exponent}"
    coefficients = tuple(map(int, entry[6]))
    lower_bound = COMPUTATIONAL_VARIABLE_LOWER_BOUNDS.get(modulus)
    proof = (
      f" certified-vars>={lower_bound['minimum_variables']} "
      f"evidence={lower_bound['status']}"
      if lower_bound else ""
    )
    rows.append(
      f"n={modulus} k=1 {kind} status=missing "
      f"production-vars={int(entry[0]) + int(entry[1]) + len(entry[7])} "
      f"production-max|Q|={max(map(abs, coefficients), default=0)}{proof}"
    )
  return "\n".join(rows) + "\n"


def _atomic_write(path: Path, contents: str) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  with temporary.open("w", encoding="utf-8", newline="\n") as stream:
    stream.write(contents)
  temporary.replace(path)


def generate(
    output: Path = DEFAULT_OUTPUT,
    active_cache: Path = DEFAULT_MODULAR_CACHE,
    research_root: Path = DEFAULT_RESEARCH_ROOT,
    candidate_paths: Sequence[Path] = (),
    provenance_reference: Path | None = DEFAULT_OUTPUT,
) -> dict:
  # Re-solving a byte-identical incumbent does not create new provenance.
  # Preserve its existing opaque proof metadata rather than replacing an
  # archive path with the incidental 'active-cache' discovery source.
  reference=output if output.exists() else provenance_reference
  old_records={};old_entries={}
  if reference is not None and reference.exists():
    old_payload=json.loads(reference.read_text(encoding='utf-8'))
    old_entries=load_modular_cache(reference)
    old_records={int(r['modulus']):r for r in old_payload['entries']}
  entries, provenance = select_entries(active_cache,research_root,candidate_paths,
      retained_entries=old_entries)
  production_frontier = production_prime_power_frontier(active_cache)
  covered_moduli = sorted(key[0] for key in entries)
  missing_moduli = sorted(set(production_frontier) - set(covered_moduli))
  base = modular_cache_payload(entries)
  payload = {
    "format": CACHE_FORMAT,
    "version": CACHE_VERSION,
    "description": (
      "Best verified zero-auxiliary max-absolute-coefficient-at-most-two "
      "atomic QUBO certificates for xy=1 modulo prime powers."
    ),
    "scope": {
      "relation": "fixed_product",
      "target": 1,
      "moduli": "primes and prime powers; composites are CRT-derived",
      "semantic_coverage": "every unit residue on each operand side",
      "auxiliary_bits": 0,
      "maximum_absolute_coefficient": 2,
    },
    "selection_priority": [
      "total_variables", "max_abs_coefficient", "asymmetric_radices",
      "nonzero_coefficients", "coefficient_l1", "maximum_side_width",
      "radices",
    ],
    "optimality_warning": (
      "Each row is best among verified observed certificates. Minimum radix "
      "expansion is proved only by a separate complete census of all smaller "
      "width layers."
    ),
    "coverage_ledger": {
      "production_prime_power_k1_relations": sorted(production_frontier),
      "covered_moduli": covered_moduli,
      "missing_moduli": missing_moduli,
      "computational_variable_lower_bounds": (
        COMPUTATIONAL_VARIABLE_LOWER_BOUNDS
      ),
    },
    "entries": base["entries"],
  }
  for record in payload["entries"]:
    key = (int(record["modulus"]), 1, False)
    entry = entries[key]
    coefficients = tuple(map(int, entry[6]))
    prime, exponent = prime_power(key[0]) or (0, 0)
    variables = int(entry[0]) + int(entry[1])
    information_bound = unit_leaf_information_bound(key[0])
    record["prime_power"] = (
      {"prime": prime, "exponent": exponent} if prime else None
    )
    record["quality"] = {
      "total_variables": variables,
      "unit_residue_count": len(unit_residues(key[0])),
      "information_lower_bound": information_bound,
      "extra_variables": variables - information_bound,
      "max_abs_coefficient": max(map(abs, coefficients), default=0),
      "symmetric_radices": (
        tuple(sorted(entry[2])) == tuple(sorted(entry[3]))
      ),
      "nonzero_coefficients": sum(value != 0 for value in coefficients),
      "coefficient_l1": sum(map(abs, coefficients)),
    }
    record["optimality_status"] = "best-verified-observed"
    record["source"] = provenance[key]
    if key in old_entries and old_entries[key]==entry:
      retained=old_records[key[0]]
      for field,value in retained.items():
        if field not in modular_cache_payload({key:entry})['entries'][0]:
          record[field]=value
      provenance[key]=record.get('source',provenance[key])
  _atomic_write(output, json.dumps(payload, indent=2) + "\n")
  _atomic_write(
    output.with_suffix(".txt"),
    render_text(entries, provenance, production_frontier),
  )
  return payload


def merge_verified_candidates(
    output: Path,
    candidate_paths: Sequence[Path],
    active_cache: Path = DEFAULT_MODULAR_CACHE,
    archive_root: Path | None = None,
) -> dict:
  """Incrementally add small audited leaves without losing prior provenance.

  Existing large compiler-certified entries are retained byte-for-byte at
  the record level, not enumerated again. Every newly supplied certificate
  receives a fresh complete integer audit. This lane does not discover or
  certify candidates absent from the supplied files.
  """
  if not candidate_paths:
    raise ValueError("incremental promotion requires explicit candidates")
  payload = json.loads(output.read_text(encoding="utf-8"))
  entries = load_modular_cache(output)
  if any(square or target != 1 or len(entry[7]) or
         max(map(abs, entry[6]), default=0) > 2 or not prime_power(modulus)
         for (modulus, target, square), entry in entries.items()):
    raise ValueError("existing catalog is not an aux-free maxQ2 prime-power unit catalog")
  records = {int(record["modulus"]): record for record in payload["entries"]}
  for path in map(Path, candidate_paths):
    supplied = json.loads(path.read_text(encoding="utf-8"))
    if supplied.get("status") != "sat" or supplied.get("mode", "product") != "product" or supplied.get("auxiliary_bits", 0):
      raise ValueError("only explicit SAT zero-auxiliary product certificates are accepted")
    if supplied.get("left_offset", 0) or supplied.get("right_offset", 0):
      raise ValueError("affine offsets require an affine catalog; never discard them")
    if any(int(value) != value for value in supplied["coefficients"]):
      raise ValueError("candidate coefficients must be exact integers, not truncated floats")
    candidate = _candidate(supplied["modulus"], supplied.get("target", 1),
                           supplied["left_basis"], supplied["right_basis"],
                           supplied["coefficients"], path.as_posix())
    if candidate is None or not prime_power(candidate["modulus"]):
      raise ValueError("candidate must be a maxQ2 unit leaf at a prime power")
    width = len(candidate["left_basis"]) + len(candidate["right_basis"])
    if width > 22 or candidate["modulus"] > 256 or width>3*(candidate['modulus']-1).bit_length():
      raise ValueError("incremental full-cube audit is capped at22 variables, modulus256 and the unchanged compact density ratio")
    # Audit even a losing/tied candidate; never trust its supplied verification.
    entry = verify_candidate(candidate)
    modulus = candidate["modulus"]
    key = (modulus, 1, False)
    if key in entries:
      old = entries[key]
      incumbent = dict(modulus=modulus, target=1, left_basis=old[2], right_basis=old[3],
                       coefficients=old[6], source=records[modulus].get("source", "existing-catalog"))
      if candidate_score(candidate) >= candidate_score(incumbent):
        continue
    entries[key] = entry
    record = modular_cache_payload({key: entry})["entries"][0]
    prime, exponent = prime_power(modulus)
    coefficients = tuple(map(int, entry[6]))
    bound = unit_leaf_information_bound(modulus)
    record.update(
      prime_power={"prime": prime, "exponent": exponent},
      quality={"total_variables": width, "unit_residue_count": len(unit_residues(modulus)),
               "information_lower_bound": bound, "extra_variables": width-bound,
               "max_abs_coefficient": max(map(abs, coefficients)),
               "symmetric_radices": tuple(sorted(entry[2])) == tuple(sorted(entry[3])),
               "nonzero_coefficients": sum(value != 0 for value in coefficients),
               "coefficient_l1": sum(map(abs, coefficients))},
      optimality_status="best-verified-observed", source=path.as_posix())
    records[modulus] = record
    if archive_root is not None:
      standalone = dict(candidate, status="sat", mode="product", auxiliary_bits=0,
                        max_abs_coefficient=record["quality"]["max_abs_coefficient"],
                        nonzero_coefficients=record["quality"]["nonzero_coefficients"],
                        coefficient_l1=record["quality"]["coefficient_l1"])
      identity = json.dumps({field:standalone[field] for field in
          ("modulus", "target", "left_basis", "right_basis", "coefficients")},sort_keys=True)
      digest = hashlib.sha256(identity.encode()).hexdigest()[:20]
      _atomic_write(archive_root / f"unit_{modulus}_maxq2_{digest}.json",
                    json.dumps(standalone, indent=2) + "\n")
  payload["entries"] = [records[modulus] for modulus in sorted(records)]
  frontier = production_prime_power_frontier(active_cache)
  ledger = payload.setdefault("coverage_ledger", {})
  ledger.update(production_prime_power_k1_relations=sorted(frontier),
                covered_moduli=sorted(records), missing_moduli=sorted(set(frontier)-set(records)))
  provenance = {key: records[key[0]].get("source", "existing-catalog") for key in entries}
  _atomic_write(output, json.dumps(payload, indent=2) + "\n")
  _atomic_write(output.with_suffix(".txt"), render_text(entries, provenance, frontier))
  return payload


def refresh_inventory(output: Path, active_cache: Path = DEFAULT_MODULAR_CACHE) -> dict:
  """Refresh production comparisons without changing verified leaf records.

  In particular, retain compiler certificates and their opaque provenance:
  this is an inventory update, not a new audit or a candidate regeneration.
  """
  payload = json.loads(output.read_text(encoding="utf-8"))
  entries = load_modular_cache(output)
  if any(square or target != 1 or len(entry[7]) or
         max(map(abs,entry[6]),default=0) > 2 or not prime_power(modulus)
         for (modulus,target,square),entry in entries.items()):
    raise ValueError("existing catalog is not an aux-free maxQ2 prime-power unit catalog")
  records = {int(record["modulus"]):record for record in payload["entries"]}
  frontier = production_prime_power_frontier(active_cache)
  payload.setdefault("coverage_ledger",{}).update(
      production_prime_power_k1_relations=sorted(frontier),
      covered_moduli=sorted(records),missing_moduli=sorted(set(frontier)-set(records)))
  provenance = {key:records[key[0]].get("source","existing-catalog") for key in entries}
  _atomic_write(output,json.dumps(payload,indent=2)+"\n")
  _atomic_write(output.with_suffix(".txt"),render_text(entries,provenance,frontier))
  return payload


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
  parser.add_argument("--active-cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--research-root", type=Path, default=DEFAULT_RESEARCH_ROOT)
  parser.add_argument('--provenance-reference',type=Path,default=DEFAULT_OUTPUT,
                      help='retain proof metadata only for byte-identical verified incumbents')
  parser.add_argument(
    "--candidate", action="append", type=Path, default=[],
    help="explicit standalone verified candidate; may be repeated",
  )
  parser.add_argument("--incremental", action="store_true",
                      help="audit explicit small candidates and preserve all existing catalog records")
  parser.add_argument("--refresh-inventory",action="store_true",
                      help="refresh production comparisons without replacing existing verified records")
  args = parser.parse_args()
  if args.refresh_inventory and (args.incremental or args.candidate):
    parser.error("inventory-only refresh cannot be combined with candidate promotion")
  if args.refresh_inventory:
    payload = refresh_inventory(args.output,args.active_cache)
    print(json.dumps({"output":str(args.output),"entries":len(payload["entries"]),
                      "verified_leaf_records_changed":False},indent=2))
    return
  payload = (merge_verified_candidates(args.output, args.candidate, args.active_cache,
               args.research_root / "standalone_verified")
             if args.incremental else generate(
               args.output, args.active_cache, args.research_root, args.candidate,args.provenance_reference))
  print(json.dumps({
    "output": str(args.output),
    "entries": len(payload["entries"]),
    "moduli": [record["modulus"] for record in payload["entries"]],
  }, indent=2))


if __name__ == "__main__":
  main()

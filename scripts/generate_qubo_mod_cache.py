"""Regenerate only compact, independently verified modular QUBO entries.

The cache is deliberately *not* a universal relation database.  Entries that
can be generated cheaply from a one-hot selector construction do not belong
here: they use one auxiliary per selected semantic pair and a dense auxiliary
clique, defeating the purpose of the CRT factoring cache.

Regeneration starts from the active verified catalog, imports exact
zero-auxiliary odd-prime certificates, and adds the solver-free compact
power-of-two unit family.  Every added entry is verified before it is written.
The recovered legacy table remains available as an explicit bootstrap
baseline, but is not the default because it would discard later promotions.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
from typing import Mapping, Sequence

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
    canonical_modular_target,
    ExistentialModularMultiplicationProblem,
    ExistentialModularSquareProblem,
    direct_prime_power_top_gcd_product_qubo,
    direct_prime_zero_product_qubo,
    direct_power_of_two_unit_product_qubo,
    direct_power_of_two_wrapped_affine_unit_product_qubo,
    qubo_energy,
    verify_existential_modular_multiplication_qubo,
)
from sat_qubo.majority_radix_qubo import direct_power_two_zero_offset_majority_qubo_r11
from sat_qubo.dyadic_terminal_fold_qubo import compile_zero_offset as compile_terminal_fold_r12
from sat_qubo.modular_cache import (
    atomic_prime_power_entries,
    DEFAULT_MODULAR_CACHE,
    load_modular_cache,
    save_modular_cache,
)
from compiler.generalized_gate_qubo import (
    GateInput,
    GeneralizedGate,
    GeneralizedGateCircuit,
    compile_generalized_gate_qubo,
)
from scripts.search_complement_modular_qubo import ComplementInvariantCegar


LEGACY_BASELINE = (
    ROOT / "research_results" / "fixed_modular_qubo"
    / "legacy_modular_qubo_cache.json"
)
DEFAULT_BASELINE = DEFAULT_MODULAR_CACHE
DEFAULT_RESEARCH_DIRECTORY = LEGACY_BASELINE.parent
DEFAULT_BASIS_CATALOGS = (
    DEFAULT_RESEARCH_DIRECTORY / "basis_pair_catalog"
    / "qubo_basis_pairs.jsonl",
    DEFAULT_RESEARCH_DIRECTORY / "basis_catalog_20260805v2"
    / "qubo_basis_catalog.jsonl",
    DEFAULT_RESEARCH_DIRECTORY / "square_compact_output_20260805"
    / "qubo_basis_catalog.jsonl",
)
# Backward-compatible name for callers that imported the former single path.
DEFAULT_BASIS_CATALOG = DEFAULT_BASIS_CATALOGS[-1]
DEFAULT_CACHE = DEFAULT_MODULAR_CACHE
DEFAULT_MAXQ2_CACHE = (
    ROOT / "sat_qubo" / "data" / "qubo_mod_n_eq_k_maxQ2.json"
)

# Keep the compact solver-free unit leaves through modulus 1024.  These are
# atomic k=1 prime-power leaves, require no auxiliary variables, and remain
# small enough to inspect directly.  Wider routed constructions stay
# generated on demand until their state-routing overhead is improved.
POWER_OF_TWO_EXPONENTS = (7, 8, 9, 10)
# Keep the solver-free top nonzero gcd classes needed to make the modulus-81
# and modulus-128 catalog coverage explicit rather than merely on-demand.
PRIME_POWER_TOP_GCD_CLASSES = ((2, 7), (3, 4))
MAX_TOTAL_VARIABLES_PER_MODULUS_BIT = 3
# Explicit finite frontier admission, not a relaxation of the automatic
# import density bound. The 8192 constructor has a replayable integer
# gate/COPY/offset proof (round561), and a42-port full semantic proof
# (round577). The41-port integer-affine pullback has independent two-order
# cube/COPY/offset proof and exact domain-weight tightening (round692..694).
# No hidden auxiliaries; retain these
# measured finite quality envelopes, not a general density relaxation.
# The40-port point has a fresh full two-order integer/interface proof in
# round743. Its Q34 is a variable/coefficient tradeoff, NOT maxQ2 progress.
# The16384 and32768 points have fresh integer component/zero-set proofs
# (round849/851 and856/857 respectively). These are finite quality envelopes,
# NOT maxQ2 entries,a uniform6r-C theorem,or a relaxation for other moduli/k.
VERIFIED_FRONTIER_LIMITS = {
    (8192, 1, False): ((40, 34), (41, 27), (42, 16), (44, 6)),
    (16384, 1, False): ((47, 19),),
    (32768, 1, False): ((57, 22),),
}
# Automatic research-directory imports currently prove correctness by a full
# Boolean-cube evaluation.  Do not let an experimental large-width payload
# turn routine cache regeneration into a 2**n job (or be trusted without a
# scalable independent certificate).
MAX_EXHAUSTIVE_IMPORT_VARIABLES = 20


def raw_word(bits: Sequence[int | bool]) -> int:
    return sum(int(bit) << index for index, bit in enumerate(bits))


def cache_entry(
    problem: ExistentialModularMultiplicationProblem,
    coefficients: Sequence[int | float],
    zero_witnesses: Sequence[
        tuple[tuple[int, int], Sequence[int], Sequence[int]]
    ],
) -> tuple:
    left_bits = len(problem.left_basis)
    right_bits = len(problem.right_basis)
    mterms = []
    raw_witnesses = []
    for semantic, original, auxiliary in zero_witnesses:
        original = tuple(map(int, original))
        auxiliary = tuple(map(int, auxiliary))
        if problem.residues(original) != tuple(semantic):
            raise AssertionError("zero witness has the wrong semantic residue")
        if not problem.is_valid(original):
            raise AssertionError("zero witness is not a valid modular pair")
        left = raw_word(original[:left_bits])
        right = raw_word(original[left_bits:])
        mterms.append((left, right, 0))
        raw_witnesses.append((left, right, auxiliary))

    auxiliary_count = max(
        (len(auxiliary) for _, _, auxiliary in raw_witnesses), default=0
    )
    subterms = [
        {
            (left, right)
            for left, right, auxiliary in raw_witnesses
            if auxiliary[index]
        }
        for index in range(auxiliary_count)
    ]
    return (
        left_bits,
        right_bits,
        tuple(problem.left_basis),
        tuple(problem.right_basis),
        (),
        tuple(mterms),
        list(coefficients),
        subterms,
    )


def square_cache_entry(
    problem: ExistentialModularSquareProblem,
    coefficients: Sequence[int | float],
    zero_witnesses: Sequence[
        tuple[tuple[int, int], Sequence[int], Sequence[int]]
    ],
) -> tuple:
    input_bits = len(problem.input_basis)
    mterms = []
    raw_witnesses = []
    for semantic, original, auxiliary in zero_witnesses:
        original = tuple(map(int, original))
        auxiliary = tuple(map(int, auxiliary))
        if problem.residues(original) != tuple(semantic):
            raise AssertionError("zero witness has the wrong square semantic")
        if not problem.is_valid(original):
            raise AssertionError("zero witness is not a valid modular square")
        operand = raw_word(original[:input_bits])
        output = raw_word(original[input_bits:])
        mterms.append((operand, 0, output))
        raw_witnesses.append((operand, output, auxiliary))

    auxiliary_count = max(
        (len(auxiliary) for _, _, auxiliary in raw_witnesses), default=0
    )
    subterms = [
        {
            (operand, 0, output)
            for operand, output, auxiliary in raw_witnesses
            if auxiliary[index]
        }
        for index in range(auxiliary_count)
    ]
    return (
        input_bits,
        0,
        tuple(problem.input_basis),
        (),
        tuple(problem.output_basis),
        tuple(mterms),
        list(coefficients),
        subterms,
    )


def load_complement_certificate(path: Path) -> tuple[tuple, tuple]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if payload.get("status") != "sat":
        raise ValueError(f"{path} is not a successful exact certificate")
    target = int(payload["target"])
    coefficients = tuple(payload["coefficients"])
    if not coefficients:
        raise ValueError(f"{path} has no QUBO coefficients")

    modulus = int(payload["modulus"])
    left_basis = tuple(payload["left_basis"])
    right_basis = tuple(payload["right_basis"])
    solver = ComplementInvariantCegar(
        modulus,
        left_basis,
        right_basis,
        target=target,
        materialize_features=False,
    )
    solver.complete_codebook(payload["selected_options"])
    problem = solver.problem
    verified, message, witnesses = (
        verify_existential_modular_multiplication_qubo(
            problem, coefficients, 0
        )
    )
    if not verified:
        raise AssertionError(f"{path} failed verification: {message}")
    # Verification deliberately returns one witness per semantic pair.  The
    # legacy cache has a stronger raw-code contract: *every* zero-energy raw
    # word must be listed in mterms.  Expanded radices can give one semantic
    # pair several valid raw representatives, so recover the complete raw
    # zero set for these small (at most 16-bit) imported certificates.
    witnesses = tuple(
        (problem.residues(original), original, ())
        for original in itertools.product((0, 1), repeat=problem.n)
        if qubo_energy(coefficients, original, ()) == 0
    )
    return (modulus, target, False), cache_entry(
        problem, coefficients, witnesses
    )


def load_scan_certificates(payload: Mapping) -> dict:
    """Import verified successful records emitted by the radix scanner."""
    if not (
        isinstance(payload.get("records"), list)
        and isinstance(payload.get("modulus"), int)
        and isinstance(payload.get("target"), int)
    ):
        return {}
    modulus = int(payload["modulus"])
    target = int(payload["target"]) % modulus
    entries = {}
    for record in payload["records"]:
        if not isinstance(record, Mapping):
            continue
        coefficients = tuple(record.get("coefficients", ()))
        auxiliary_bits = record.get("auxiliary_bits")
        if not coefficients or not isinstance(auxiliary_bits, int):
            continue
        problem = ExistentialModularMultiplicationProblem(
            modulus,
            target,
            tuple(record["left_basis"]),
            tuple(record["right_basis"]),
            # Composite target classes need only cover residues that can
            # participate in xy=target.  Exhaustive verification below still
            # rejects a missing compatible semantic pair.
            _coverage_proved=True,
        )
        verified, message, witnesses = (
            verify_existential_modular_multiplication_qubo(
                problem, coefficients, auxiliary_bits
            )
        )
        if not verified:
            raise AssertionError(
                f"scanner certificate failed verification: {message}"
            )
        witnesses = tuple(
            (problem.residues(original), original, auxiliary)
            for original in itertools.product((0, 1), repeat=problem.n)
            for auxiliary in itertools.product(
                (0, 1), repeat=auxiliary_bits
            )
            if qubo_energy(coefficients, original, auxiliary) == 0
        )
        key = (modulus, target, False)
        entry = cache_entry(problem, coefficients, witnesses)
        current = entries.get(key)
        if current is None or cache_entry_score(entry) < cache_entry_score(
            current
        ):
            entries[key] = entry
    return canonicalize_product_target_entries(entries)


def load_fixed_search_certificate(payload: Mapping) -> dict:
    """Import one verified standalone fixed-product search result.

    ``search_fixed_modular_qubo.py`` writes a single certificate rather than
    the scanner's ``records`` envelope.  Keeping this loader separate makes
    those focused Gurobi campaigns first-class catalog inputs instead of
    requiring a lossy, hand-written format conversion.
    """
    required = {
        "modulus",
        "target",
        "left_basis",
        "right_basis",
        "auxiliary_bits",
        "coefficients",
    }
    if not required.issubset(payload):
        return {}
    if (
        payload.get("status") != "sat"
        or payload.get("relation") == "square"
        or payload.get("mode") == "square"
        or "records" in payload
    ):
        return {}
    coefficients = tuple(payload["coefficients"])
    auxiliary_bits = payload["auxiliary_bits"]
    if not coefficients or not isinstance(auxiliary_bits, int):
        return {}
    modulus = int(payload["modulus"])
    target = int(payload["target"]) % modulus
    problem = ExistentialModularMultiplicationProblem(
        modulus,
        target,
        tuple(payload["left_basis"]),
        tuple(payload["right_basis"]),
        # Some compact composite leaves intentionally omit residue classes
        # whose gcd with n makes xy=target impossible.  The verifier checks
        # every compatible semantic pair and therefore supplies the precise
        # relation-relative coverage test needed here.
        _coverage_proved=True,
    )
    if problem.n > MAX_EXHAUSTIVE_IMPORT_VARIABLES:
        return {}
    verified, message, witnesses = (
        verify_existential_modular_multiplication_qubo(
            problem, coefficients, auxiliary_bits
        )
    )
    if not verified:
        raise AssertionError(
            f"standalone search certificate failed verification: {message}"
        )
    witnesses = tuple(
        (problem.residues(original), original, auxiliary)
        for original in itertools.product((0, 1), repeat=problem.n)
        for auxiliary in itertools.product((0, 1), repeat=auxiliary_bits)
        if qubo_energy(coefficients, original, auxiliary) == 0
    )
    return {
        (modulus, target, False): cache_entry(
            problem, coefficients, witnesses
        )
    }


def load_square_scan_certificates(payload: Mapping) -> dict:
    """Import verified successful modular-square radix scan records."""
    if not (
        payload.get("relation") == "square"
        and isinstance(payload.get("records"), list)
        and isinstance(payload.get("modulus"), int)
    ):
        return {}
    modulus = int(payload["modulus"])
    entries = {}
    for record in payload["records"]:
        if not isinstance(record, Mapping):
            continue
        coefficients = tuple(record.get("coefficients", ()))
        auxiliary_bits = record.get("auxiliary_bits")
        if not coefficients or not isinstance(auxiliary_bits, int):
            continue
        problem = ExistentialModularSquareProblem(
            modulus,
            tuple(record["input_basis"]),
            tuple(record["output_basis"]),
        )
        verified, message, _witnesses = (
            verify_existential_modular_multiplication_qubo(
                problem, coefficients, auxiliary_bits
            )
        )
        if not verified:
            raise AssertionError(
                f"square scanner certificate failed verification: {message}"
            )
        # Preserve the legacy raw-minterm contract by listing every raw word
        # that actually attains zero.  Current square discovery is normally
        # zero-auxiliary; the loop also handles compact auxiliary results.
        witnesses = tuple(
            (problem.residues(original), original, auxiliary)
            for original in itertools.product((0, 1), repeat=problem.n)
            for auxiliary in itertools.product(
                (0, 1), repeat=auxiliary_bits
            )
            if qubo_energy(coefficients, original, auxiliary) == 0
        )
        key = (modulus, -1, True)
        entry = square_cache_entry(problem, coefficients, witnesses)
        current = entries.get(key)
        if current is None or cache_entry_score(entry) < cache_entry_score(
            current
        ):
            entries[key] = entry
    return entries


def load_fixed_square_search_certificate(payload: Mapping) -> dict:
    """Import one exhaustively verified standalone modular-square result."""
    if not (
        payload.get("status") == "sat"
        and (
            payload.get("relation") == "square"
            or payload.get("mode") == "square"
        )
        and "coefficients" in payload
        and "auxiliary_bits" in payload
        and "modulus" in payload
    ):
        return {}
    input_basis = payload.get("input_basis", payload.get("left_basis"))
    output_basis = payload.get("output_basis", payload.get("right_basis"))
    if input_basis is None or output_basis is None:
        return {}
    coefficients = tuple(payload["coefficients"])
    auxiliary_bits = payload["auxiliary_bits"]
    if not coefficients or not isinstance(auxiliary_bits, int):
        return {}
    modulus = int(payload["modulus"])
    problem = ExistentialModularSquareProblem(
        modulus, tuple(input_basis), tuple(output_basis)
    )
    if problem.n > MAX_EXHAUSTIVE_IMPORT_VARIABLES:
        return {}
    verified, message, _witnesses = (
        verify_existential_modular_multiplication_qubo(
            problem, coefficients, auxiliary_bits
        )
    )
    if not verified:
        raise AssertionError(
            f"standalone square certificate failed verification: {message}"
        )
    witnesses = tuple(
        (problem.residues(original), original, auxiliary)
        for original in itertools.product((0, 1), repeat=problem.n)
        for auxiliary in itertools.product((0, 1), repeat=auxiliary_bits)
        if qubo_energy(coefficients, original, auxiliary) == 0
    )
    return {
        (modulus, -1, True): square_cache_entry(
            problem, coefficients, witnesses
        )
    }


def load_generalized_gate_chain_certificate(payload: Mapping) -> dict:
    """Recompile and exhaustively verify a direct circuit-chain certificate."""
    if not (
        payload.get("format") == "cryptoqubo.generalized-gate-radix-chain"
        and payload.get("status") == "sat"
    ):
        return {}
    gates = tuple(
        GeneralizedGate(
            str(gate["output"]),
            str(gate["operation"]),
            tuple(GateInput(**item) for item in gate["inputs"]),
            bool(gate.get("output_inverted", False)),
        )
        for gate in payload["gates"]
    )
    output_bindings = tuple(
        GateInput(**binding) for binding in payload["output_bindings"]
    )
    left_basis = tuple(map(int, payload["left_basis"]))
    right_basis = tuple(map(int, payload["right_basis"]))
    circuit = GeneralizedGateCircuit(
        tuple(f"x{index}" for index in range(len(left_basis))),
        tuple(f"y{index}" for index in range(len(right_basis))),
        gates,
        output_bindings,
    )
    compiled = compile_generalized_gate_qubo(circuit)
    n = compiled.semantic_variables
    nsubs = compiled.auxiliary_variables
    pairs = {
        (first, second): coefficient
        for first, second, coefficient in compiled.quadratic
    }
    coefficients = (
        *compiled.linear[:n],
        *(pairs.get((first, second), 0)
          for first in range(n) for second in range(first + 1, n)),
        *(pairs.get((original, n + auxiliary), 0)
          for auxiliary in range(nsubs) for original in range(n)),
        *compiled.linear[n:],
        *(pairs.get((n + first, n + second), 0)
          for first in range(nsubs)
          for second in range(first + 1, nsubs)),
        compiled.offset,
    )
    modulus = int(payload["modulus"])
    relation = payload["relation"]
    if relation == "square":
        problem = ExistentialModularSquareProblem(
            modulus, left_basis, right_basis
        )
        key = (modulus, -1, True)
        make_entry = square_cache_entry
    elif relation == "fixed_product":
        problem = ExistentialModularMultiplicationProblem(
            modulus,
            left_basis,
            right_basis,
            int(payload["target"]),
        )
        key = (modulus, int(payload["target"]), False)
        make_entry = cache_entry
    else:
        raise ValueError(f"unknown generalized-gate relation {relation!r}")
    verified, message, witnesses = (
        verify_existential_modular_multiplication_qubo(
            problem, coefficients, nsubs
        )
    )
    if not verified:
        raise AssertionError(
            f"generalized-gate chain certificate failed verification: {message}"
        )
    return {key: make_entry(problem, coefficients, witnesses)}


def compact_entries(
    results_directory: Path,
    modified_after: float | None = None,
) -> dict:
    entries = {}
    # Successful complement certificates are self-identifying. Automatically
    # importing every exact verified result means extending the database no
    # longer requires maintaining a second filename allow-list.
    # Accepted focused dyadic campaigns live in timestamped subdirectories so
    # their solver logs and controls remain together.  Include those exact
    # certificate directories without recursively ingesting every exploratory
    # JSON artifact under research_results.
    paths = {
        *results_directory.glob("*.json"),
        *results_directory.glob("dyadic_q16_*/*.json"),
    }
    # Promoted focused certificates are authoritative catalog inputs even
    # though they live one level below the large research directory. Always
    # revisit this deliberately small directory: an older promoted witness
    # can become preferable after the catalog ranking policy changes.
    standalone_paths = set(
        (results_directory / "standalone_verified").glob("*.json")
    )
    paths.update(standalone_paths)
    for path in sorted(paths):
        # The active cache already contains every result imported by its last
        # regeneration.  In the normal incremental path, revisit only research
        # artifacts written since then.  A rebuild from a distinct baseline
        # still performs the complete historical scan.
        if (
            path not in standalone_paths
            and modified_after is not None
            and path.stat().st_mtime <= modified_after
        ):
            continue
        try:
            payload = json.loads(path.read_text(encoding="utf-8"))
        except (json.JSONDecodeError, OSError):
            continue
        if (
            payload.get("format")
            == "cryptoqubo.generalized-gate-radix-chain"
        ):
            additions = load_generalized_gate_chain_certificate(payload)
        elif (
            payload.get("relation") == "square"
            or payload.get("mode") == "square"
        ):
            additions = (
                load_square_scan_certificates(payload)
                if isinstance(payload.get("records"), list)
                else load_fixed_square_search_certificate(payload)
            )
        elif (
            isinstance(payload, dict)
            and "records" not in payload
            and "auxiliary_bits" in payload
        ):
            additions = load_fixed_search_certificate(payload)
        elif not (
            isinstance(payload, dict)
            and payload.get("status") == "sat"
            and all(field in payload for field in (
                "modulus",
                "target",
                "left_basis",
                "right_basis",
                "selected_options",
                "coefficients",
            ))
        ):
            additions = load_scan_certificates(payload)
        else:
            key, entry = load_complement_certificate(path)
            additions = {key: entry}
        for key, entry in additions.items():
            current = entries.get(key)
            if current is None or cache_entry_score(entry) < cache_entry_score(
                current
            ):
                entries[key] = entry

    for exponent in POWER_OF_TWO_EXPONENTS:
        problem, encoding = direct_power_of_two_unit_product_qubo(exponent)
        key = (problem.modulus, 1, False)
        candidate = cache_entry(
            problem, encoding.coefficients, encoding.zero_witnesses
        )
        current = entries.get(key)
        if current is None or cache_entry_score(candidate) < cache_entry_score(
            current
        ):
            entries[key] = candidate

    # Exact 1-A*B interface wrappers of the finite affine maxQ2 sources.
    # Only r=8..10 are certified here: never imply an all-width compact family.
    for exponent in (8,9,10):
        problem,encoding=direct_power_of_two_wrapped_affine_unit_product_qubo(exponent)
        key=(problem.modulus,1,False)
        candidate=cache_entry(problem,encoding.coefficients,encoding.zero_witnesses)
        if key not in entries or cache_entry_score(candidate)<cache_entry_score(entries[key]):
            entries[key]=candidate

    # One further finite base case, independently proved through local-cell
    # truth tables, exact quadratic alias identities and all1024 unit pairs.
    # 31 variables fit the unchanged density cap33. Wider routed or nested
    # constructors remain on demand; this is not a uniform linear family.
    problem,encoding=direct_power_two_zero_offset_majority_qubo_r11()
    candidate=cache_entry(problem,encoding.coefficients,encoding.zero_witnesses)
    key=(problem.modulus,1,False)
    if key not in entries or cache_entry_score(candidate)<cache_entry_score(entries[key]):
        entries[key]=candidate

    # A independently complete20-bit integer cell plus eleven COPY relations
    # proves the34-bit source cube. The exact1-A*B wrapper has36 radix ports,
    # meeting (not changing) the r=12 density limit. This finite base case
    # must never be mistaken for a uniform linear inverse construction.
    problem,encoding=compile_terminal_fold_r12()
    candidate=cache_entry(problem,encoding.coefficients,encoding.zero_witnesses)
    key=(problem.modulus,1,False)
    if key not in entries or cache_entry_score(candidate)<cache_entry_score(entries[key]):
        entries[key]=candidate

    for prime, exponent in PRIME_POWER_TOP_GCD_CLASSES:
        problem, encoding = direct_prime_power_top_gcd_product_qubo(
            prime, exponent
        )
        key = (problem.modulus, problem.target, False)
        entries[key] = cache_entry(
            problem, encoding.coefficients, encoding.zero_witnesses
        )
    return entries


def basis_catalog_entries(path: Path) -> dict:
    """Load verified zero-auxiliary basis certificates into cache form.

    Only the canonical gcd-class target is retained. Multiplying one radix by
    a unit transports the same raw QUBO to every associate target on demand;
    materializing those copies would add no mathematical information.
    """
    if not path.exists():
        return {}
    import numpy as np

    # A basis catalog may contain thousands of certificates for the same
    # canonical target.  The production cache can retain only the
    # lexicographically best one, so rank the cheap certificate metadata first
    # and exhaustively verify only the winners.  Full-catalog auditing remains
    # the responsibility of the catalog campaign/audit scripts.
    candidates = {}
    for line_number, line in enumerate(
        path.read_text(encoding="utf-8").splitlines(), start=1
    ):
        if not line.strip():
            continue
        try:
            record = json.loads(line)
            if (
                record.get("status", "sat") != "sat"
                or not record.get("coefficients")
            ):
                continue
            modulus = int(record["modulus"])
            coefficients = tuple(map(int, record["coefficients"]))
            left_basis = tuple(map(int, record["left_basis"]))
            right_basis = tuple(map(int, record["right_basis"]))
            mode = record["mode"]
            if mode == "product":
                target = int(record["target"]) % modulus
                canonical_target = (
                    0 if target == 0 else
                    canonical_modular_target(modulus, target)[0]
                )
                key = (modulus, canonical_target, False)
            elif mode == "square":
                target = -1
                key = (modulus, -1, True)
            else:
                continue
        except (KeyError, TypeError, ValueError, json.JSONDecodeError) as error:
            raise ValueError(
                f"malformed basis-catalog record {path}:{line_number}"
            ) from error

        magnitudes = tuple(map(abs, coefficients))
        score = (
            len(left_basis) + len(right_basis),
            max(magnitudes, default=0),
            int(
                mode == "product"
                and tuple(sorted(left_basis)) != tuple(sorted(right_basis))
            ),
            sum(value != 0 for value in coefficients),
            sum(magnitudes),
            max(len(left_basis), len(right_basis)),
        )
        candidate = (
            score,
            line_number,
            modulus,
            target,
            mode,
            left_basis,
            right_basis,
            coefficients,
        )
        current = candidates.get(key)
        if current is None or candidate[:2] < current[:2]:
            candidates[key] = candidate

    entries = {}
    cube_cache = {}
    for (
        _score,
        line_number,
        modulus,
        target,
        mode,
        left_basis,
        right_basis,
        coefficients,
    ) in candidates.values():
        if mode == "product":
            problem = ExistentialModularMultiplicationProblem(
                modulus, target, left_basis, right_basis,
                _coverage_proved=True,
            )
        else:
            problem = ExistentialModularSquareProblem(
                modulus, left_basis, right_basis
            )

        if problem.n not in cube_cache:
            words = np.arange(1 << problem.n, dtype=np.uint64)
            shifts = np.arange(problem.n, dtype=np.uint64)
            bits = ((words[:, None] >> shifts[None, :]) & 1).astype(np.int64)
            features = [bits]
            features.extend(
                (bits[:, first] * bits[:, second])[:, None]
                for first in range(problem.n)
                for second in range(first + 1, problem.n)
            )
            features.append(np.ones((len(bits), 1), dtype=np.int64))
            cube_cache[problem.n] = bits, np.concatenate(features, axis=1)
        bits, features = cube_cache[problem.n]
        if len(coefficients) != features.shape[1]:
            raise ValueError(
                f"invalid basis-catalog record {path}:{line_number}: "
                f"expected {features.shape[1]} coefficients"
            )
        split = len(left_basis)
        left_values = bits[:, :split] @ np.asarray(left_basis, dtype=np.int64)
        right_values = bits[:, split:] @ np.asarray(right_basis, dtype=np.int64)
        left_values %= modulus
        right_values %= modulus
        if mode == "product":
            valid_mask = left_values * right_values % modulus == target
        else:
            valid_mask = left_values * left_values % modulus == right_values
        energies = features @ np.asarray(coefficients, dtype=np.int64)
        if np.any(energies[valid_mask] < 0) or np.any(energies[~valid_mask] < 1):
            raise ValueError(
                f"invalid basis-catalog record {path}:{line_number}: "
                "energy separation failed"
            )
        valid_semantics = {
            (int(left_values[row]), int(right_values[row]))
            for row in np.flatnonzero(valid_mask)
        }
        zero_by_semantic = {}
        for row in np.flatnonzero(valid_mask & (energies == 0)):
            semantic = (int(left_values[row]), int(right_values[row]))
            zero_by_semantic.setdefault(semantic, tuple(map(int, bits[row])))
        missing = valid_semantics - set(zero_by_semantic)
        if missing:
            raise ValueError(
                f"invalid basis-catalog record {path}:{line_number}: "
                f"missing {len(missing)} semantic zero witnesses"
            )
        witnesses = tuple(
            (semantic, zero_by_semantic[semantic], ())
            for semantic in sorted(zero_by_semantic)
        )
        if mode == "square":
            additions = {
                (modulus, -1, True): square_cache_entry(
                    problem, coefficients, witnesses
                )
            }
        else:
            additions = {
                (modulus, target, False): cache_entry(
                    problem, coefficients, witnesses
                )
            }
        entries = merge_best_entries(entries, additions)
    return canonicalize_product_target_entries(entries)


def canonicalize_product_target_entries(entries: Mapping) -> dict:
    """Collapse product entries to one representative per unit orbit."""
    canonical = {}
    for (modulus, target, square), entry in entries.items():
        if square or target in (-1, 0):
            additions = {(modulus, target, square): entry}
        else:
            divisor, unit = canonical_modular_target(modulus, target)
            inverse = pow(unit, -1, modulus)
            right_basis = tuple(
                (inverse * int(weight)) % modulus or modulus
                for weight in entry[3]
            )
            normalized = (
                entry[0], entry[1], entry[2], right_basis,
                entry[4], entry[5], entry[6], entry[7],
            )
            additions = {(modulus, divisor, False): normalized}
        canonical = merge_best_entries(canonical, additions)
    return canonical


def admitted_finite_frontier_entry(key, entry) -> bool:
    limits = VERIFIED_FRONTIER_LIMITS.get(key)
    if limits is None or entry[7] or entry[4]:
        return False
    return any(int(entry[0]) + int(entry[1]) <= variables
               and max(map(abs, entry[6]), default=0) <= maxq
               for variables, maxq in limits)


def reject_inefficient_entries(soldict: Mapping) -> None:
    density_offenders = []
    for key, entry in soldict.items():
        modulus = key[0]
        modulus_bits = (modulus - 1).bit_length()
        original_variables = (
            int(entry[0]) + int(entry[1]) + len(entry[4])
        )
        total_variables = original_variables + len(entry[7])
        if (
            total_variables
            > MAX_TOTAL_VARIABLES_PER_MODULUS_BIT * modulus_bits
            and not admitted_finite_frontier_entry(key, entry)
        ):
            density_offenders.append((
                key, total_variables, modulus_bits
            ))
    if density_offenders:
        raise ValueError(
            "cache entries exceed the total-variable density limit "
            f"{MAX_TOTAL_VARIABLES_PER_MODULUS_BIT}: "
            f"{density_offenders}"
        )


def cache_entry_score(entry: Sequence) -> tuple:
    """Rank total variables, then prefer radix state over auxiliaries.

    At a fixed total-variable count, an exposed radix coordinate is reusable
    arithmetic state while an auxiliary is an opaque minimization witness.
    Coefficient magnitude, shared-radix structure, and sparsity remain the
    subsequent annealer-quality objectives.
    """
    coefficients = tuple(entry[6])
    auxiliaries = len(entry[7])
    original_variables = int(entry[0]) + int(entry[1]) + len(entry[4])
    magnitudes = tuple(abs(value) for value in coefficients)
    # Product operands are interchangeable, and coordinate permutations are
    # free. Prefer a shared radix multiset after variable/auxiliary burden and
    # peak coefficient. Square input/output coordinates have distinct roles.
    asymmetric_radices = (
        0 if len(entry[4]) else
        int(tuple(sorted(entry[2])) != tuple(sorted(entry[3])))
    )
    return (
        original_variables + auxiliaries,
        auxiliaries,
        max(magnitudes, default=0),
        asymmetric_radices,
        sum(value != 0 for value in coefficients),
        sum(magnitudes),
        max(int(entry[0]), int(entry[1]), len(entry[4])),
    )


def merge_best_entries(baseline: Mapping, additions: Mapping) -> dict:
    """Merge without replacing a variable-better certificate by a worse one."""
    merged = dict(baseline)
    for key, entry in additions.items():
        current = merged.get(key)
        if current is None or cache_entry_score(entry) < cache_entry_score(
            current
        ):
            merged[key] = entry
    return merged


def rebuild_complete_zero_minterms(entries: Mapping) -> dict:
    """Rebuild the cache's complete raw zero sets from its QUBOs.

    Coefficient polishing can expose additional zero representatives without
    changing the represented semantic relation.  Carrying the incumbent's old
    minterm list across such an update violates the legacy cache contract, so
    regeneration derives witnesses from the final coefficient vector rather
    than trusting source metadata.
    """
    rebuilt = {}
    for (modulus, target, square), entry in entries.items():
        auxiliary_bits = len(entry[7])
        if square:
            problem = ExistentialModularSquareProblem(
                modulus, tuple(entry[2]), tuple(entry[4])
            )
        else:
            problem = ExistentialModularMultiplicationProblem(
                modulus,
                target,
                tuple(entry[2]),
                tuple(entry[3]),
                _coverage_proved=True,
            )
        total_variables = problem.n + auxiliary_bits
        if total_variables > MAX_EXHAUSTIVE_IMPORT_VARIABLES:
            raise ValueError(
                "cannot rebuild complete zero minterms for "
                f"{(modulus, target, square)} with {total_variables} bits"
            )
        witnesses = tuple(
            (problem.residues(original), original, auxiliary)
            for original in itertools.product((0, 1), repeat=problem.n)
            for auxiliary in itertools.product(
                (0, 1), repeat=auxiliary_bits
            )
            if qubo_energy(entry[6], original, auxiliary) == 0
        )
        rebuilt[modulus, target, square] = (
            square_cache_entry(problem, entry[6], witnesses)
            if square else cache_entry(problem, entry[6], witnesses)
        )
    return rebuilt


def add_solver_free_prime_zero_classes(entries: Mapping) -> dict:
    """Add target-zero formulas for every cached prime radix pair."""
    from sympy import isprime

    enriched = dict(entries)
    moduli = sorted({
        modulus
        for modulus, _target, square in enriched
        if not square and isprime(modulus)
    })
    for modulus in moduli:
        key = (modulus, 0, False)
        if key in enriched:
            continue
        candidates = [
            entry
            for (cached_modulus, target, square), entry in enriched.items()
            if (
                cached_modulus == modulus
                and not square
                and target not in (0, -1)
            )
        ]
        if not candidates:
            continue
        source = min(candidates, key=cache_entry_score)
        problem = ExistentialModularMultiplicationProblem(
            modulus, 0, source[2], source[3]
        )
        encoding = direct_prime_zero_product_qubo(
            modulus, source[2], source[3]
        )
        enriched[key] = cache_entry(
            problem, encoding.coefficients, encoding.zero_witnesses
        )
    return enriched


def regenerate(
    cache: Path = DEFAULT_CACHE,
    baseline: Path = DEFAULT_BASELINE,
    research_directory: Path = DEFAULT_RESEARCH_DIRECTORY,
    basis_catalog: Path | Sequence[Path] = DEFAULT_BASIS_CATALOGS,
    maxq2_cache: Path = DEFAULT_MAXQ2_CACHE,
) -> dict:
    soldict = canonicalize_product_target_entries(load_modular_cache(baseline))
    # The maintained active cache already satisfies the complete-raw-zero-set
    # contract.  Re-enumerating every Boolean cube on every incremental
    # regeneration made a no-change rebuild take minutes.  Alternate bootstrap
    # baselines are not trusted and receive the one-time repair here; every
    # research/certificate loader below likewise constructs complete witnesses
    # before returning an entry.
    if baseline.resolve() != DEFAULT_BASELINE.resolve():
        soldict = rebuild_complete_zero_minterms(soldict)
    # The bounded-coefficient catalog is an authoritative subset of this
    # general catalog. Merge it explicitly so a newly discovered max-Q2 leaf
    # cannot be shadowed by a larger or less sparse unrestricted certificate.
    if maxq2_cache.exists() and maxq2_cache.resolve() != baseline.resolve():
        soldict = merge_best_entries(
            soldict,
            canonicalize_product_target_entries(
                load_modular_cache(maxq2_cache)
            ),
        )
    incremental_since = None
    if baseline.exists() and (
        baseline.resolve() == DEFAULT_BASELINE.resolve()
        or (cache.exists() and baseline.resolve() == cache.resolve())
    ):
        # The maintained baseline already incorporates every older accepted
        # research artifact.  This also keeps deterministic regeneration to a
        # temporary output path incremental instead of rescanning history.
        incremental_since = baseline.stat().st_mtime
    soldict = merge_best_entries(
        soldict,
        canonicalize_product_target_entries(compact_entries(
            research_directory,
            modified_after=incremental_since,
        )),
    )
    basis_catalogs = (
        (basis_catalog,)
        if isinstance(basis_catalog, Path)
        else tuple(map(Path, basis_catalog))
    )
    for catalog in basis_catalogs:
        soldict = merge_best_entries(
            soldict,
            canonicalize_product_target_entries(
                basis_catalog_entries(catalog)
            ),
        )
    soldict = add_solver_free_prime_zero_classes(soldict)
    # Non-prime-power moduli are exact CRT-derived objects, not atomic leaves.
    # Filter at the final publication boundary so imported historical research
    # can still be inspected without repopulating the active catalog.
    soldict = atomic_prime_power_entries(soldict)
    reject_inefficient_entries(soldict)
    save_modular_cache(cache, soldict)
    return soldict


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache", type=Path, default=DEFAULT_CACHE)
    parser.add_argument("--baseline", type=Path, default=DEFAULT_BASELINE)
    parser.add_argument(
        "--maxq2-cache", type=Path, default=DEFAULT_MAXQ2_CACHE,
        help="authoritative bounded-coefficient catalog to merge",
    )
    parser.add_argument(
        "--research-directory",
        type=Path,
        default=DEFAULT_RESEARCH_DIRECTORY,
    )
    parser.add_argument(
        "--basis-catalog",
        type=Path,
        action="append",
        default=None,
        help=(
            "basis-certificate JSONL to merge; may be repeated "
            "(default: merge every authoritative catalog)"
        ),
    )
    args = parser.parse_args()
    soldict = regenerate(
        args.cache,
        args.baseline,
        args.research_directory,
        args.basis_catalog or DEFAULT_BASIS_CATALOGS,
        args.maxq2_cache,
    )
    auxiliary_histogram: dict[int, int] = {}
    for entry in soldict.values():
        count = len(entry[7])
        auxiliary_histogram[count] = auxiliary_histogram.get(count, 0) + 1
    print(
        f"wrote {len(soldict)} compact entries to {args.cache} "
        f"({args.cache.stat().st_size} bytes); "
        f"auxiliary histogram={auxiliary_histogram}"
    )


if __name__ == "__main__":
    main()

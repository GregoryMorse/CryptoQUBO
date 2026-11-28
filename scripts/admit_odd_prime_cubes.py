"""Build, independently verify, and optionally publish compact odd-prime cubes."""

import argparse
from collections import defaultdict
import hashlib
from itertools import combinations, product
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from compiler.odd_prime_cube import _program, construct
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, inverse_leaf_fingerprint, metrics, residues, verify_shared_leaf,
    verify_shared_leaf_certificate,
)
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_round244_1024 import shared_summary


def audit_from_local_truth_tables(leaf):
    """Recover the submitted polynomial by finite differences on local cells."""
    p = leaf["odd_prime_cube"]["prime"]
    _, (_, root_sign, mags, low, signs, highs, gates) = _program(p)
    polys = defaultdict(int)
    total_atom_rows = 0

    def emit(ports, energy):
        nonlocal total_atom_rows
        table = [energy(*(v >> i & 1 for i in range(len(ports)))) for v in range(1 << len(ports))]
        if min(table) < 0:
            raise ValueError("negative local prime cube atom")
        total_atom_rows += len(table)
        for bit in range(len(ports)):
            for mask in range(len(table)):
                if mask >> bit & 1:
                    table[mask] -= table[mask ^ (1 << bit)]
        for mask, value in enumerate(table):
            if value:
                scope = tuple(sorted(v for i, v in enumerate(ports) if mask >> i & 1))
                if len(scope) > 2:
                    raise ValueError("local truth table failed quadratic reconstruction")
                polys[scope] += value

    for ports in (mags.values(), low.values()):
        for a, b in combinations(ports, 2):
            emit((a, b), lambda x, y: int(x == y == 1))
    for j in low:
        emit((low[j], signs[j]), lambda m, s: int(s > m))
    outputs = {}
    for op, a, b, z in gates:
        if op == "and":
            emit((a, b, z), lambda x, y, t: 0 if t == (x & y) else (3 if t and x == y == 0 else 1))
            outputs[frozenset((a, b))] = z
        else:
            c = outputs[frozenset((a, b))]
            emit((a, b, c, z), lambda x, y, k, t: (t-x-y+2*k)**2)
    c, h, q = _zero_auxiliary_terms(leaf["coefficients"], leaf["variables"])
    unpacked = {(): c, **{(i,): b for i, b in enumerate(h)}, **q}
    if {k: v for k, v in polys.items() if v} != {k: v for k, v in unpacked.items() if v}:
        raise ValueError("local truth-table reconstruction disagreed with catalog coefficients")

    # Enumerate x rather than the program's input cube. Decode the unique
    # balanced residue sequence separately and reconstruct a state for it.
    d, m = (p-1)//2, leaf["modulus"]
    high_choices = {}
    for bits in product((0, 1), repeat=len(highs)):
        value = sum(w*b for (_, w), b in zip(highs, bits))-d
        high_choices.setdefault(value, dict((v, b) for (v, _), b in zip(highs, bits)))

    def balanced(x):
        return (x+d) % p-d

    for x in range(1, m):
        if x % p == 0:
            continue
        first = balanced(x)
        remaining = (x-first)//p
        digit = balanced(remaining)
        high_digit = balanced((remaining-digit)//p)
        values = {root_sign: int(first < 0), **(high_choices[high_digit])}
        if abs(first) > 1:
            values[mags[abs(first)]] = 1
        if digit:
            values[low[abs(digit)]] = 1
            values[signs[abs(digit)]] = int(digit < 0)
        for op, a, b, z in gates:
            s, t = values.get(a, 0), values.get(b, 0)
            values[z] = s*t if op == "and" else (s+t) % 2
        state = tuple(values.get(i, 0) for i in range(leaf["variables"]))
        energy = sum(v*all(state[i] for i in k) for k, v in unpacked.items() if v)
        if energy or residues(leaf, state) != (x, pow(x, -1, m)):
            raise ValueError("independent inverse-indexed prime cube witness failed")
    return dict(status="verified", local_truth_table_rows=total_atom_rows,
                polynomial_matches=True, witnesses_by_left_residue=p**3-p**2)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--primes", type=int, choices=(5, 7), nargs="+", default=(5, 7))
    p.add_argument("--commit", action="store_true")
    args = p.parse_args()
    if args.output.exists():
        p.error("use a fresh publication receipt")
    before = SHARED_CATALOG.read_bytes()
    payload = json.loads(before)
    live = set(e["modulus"] for e in payload["entries"])
    added = []
    for prime in sorted(set(args.primes)):
        leaf = construct(prime)
        modulus = leaf["modulus"]
        if modulus in live:
            raise ValueError("refusing to replace a live default")
        score = metrics(leaf)
        if leaf["auxiliary_bits"] or leaf["variables"] > 4*(modulus-1).bit_length() or score["maxQ"] > 64:
            raise ValueError("compact zero-hidden-auxiliary admission criteria not met")
        leaf["verification"] = proof = verify_shared_leaf_certificate(leaf)
        leaf["independent_atom_audit"] = atom = audit_from_local_truth_tables(leaf)
        if leaf["variables"] <= 24:
            deadline = time.monotonic()+45
            vector = verify_shared_leaf(leaf, deadline=deadline)
            oracle = GrayHalfCubeOracle(dict(leaf, width=leaf["variables"]))
            bad, gray = oracle.scan(leaf["coefficients"], exact=True, deadline=deadline)
            if (bad or gray["status"] != "verified"
                    or gray["assignments"] != 1 << leaf["variables"]
                    or gray["all_zero_words"] != proof["all_zero_words"]
                    or vector["all_zero_words"] != proof["all_zero_words"]):
                raise ValueError("full-cube integer audit disagreed with prime cube proof")
            leaf["full_cube_audit"] = gray
        leaf.update(metrics=score, source="compiler/odd_prime_cube.py",
                    proof_scope="exact compositional zero graph, independently audited")
        added.append(leaf)
        print("VERIFIED", modulus, leaf["variables"], score, atom, flush=True)
    payload["entries"].extend(added)
    payload["entries"].sort(key=lambda e: e["modulus"])
    content = shared_summary(payload)
    directory = args.output.parent
    atomic_json(directory/"staged_cube_catalog.json", payload)
    atomic_text(directory/"staged_cube_catalog.txt", content)
    report = dict(status="staged", published=False, before_sha256=sha(before),
                  records=[dict(modulus=e["modulus"], variables=e["variables"], metrics=e["metrics"],
                                fingerprint=inverse_leaf_fingerprint(e), verification=e["verification"],
                                independent_atom_audit=e["independent_atom_audit"],
                                full_cube_audit=e.get("full_cube_audit")) for e in added])
    if args.commit:
        if SHARED_CATALOG.read_bytes() != before:
            raise ValueError("catalog changed during prime cube audits")
        atomic_text(directory/"before_shared_catalog.json", before.decode("utf-8"))
        atomic_text(directory/"before_shared_catalog.txt", SHARED_CATALOG.with_suffix(".txt").read_text("utf-8"))
        atomic_json(SHARED_CATALOG, payload)
        atomic_text(SHARED_CATALOG.with_suffix(".txt"), content)
        report.update(status="published", published=True, after_sha256=sha(SHARED_CATALOG.read_bytes()))
    atomic_json(args.output, report)


if __name__ == "__main__":
    main()

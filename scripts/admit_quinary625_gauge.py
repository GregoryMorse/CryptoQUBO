"""Verify and admit a smaller-coefficient Boolean gauge of the live 625 leaf."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from compiler.odd_prime_affine_elimination import audit_substitution, construct, projected_left_decoder
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, inverse_leaf_fingerprint, metrics, residues, shared_leaf_rank,
    verify_shared_leaf_certificate,
)
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_round244_1024 import shared_summary


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--commit", action="store_true")
    args = p.parse_args()
    if args.output.exists():
        p.error("fresh receipt required")
    raw = SHARED_CATALOG.read_bytes()
    bank = json.loads(raw)
    source = [e for e in bank["entries"] if e["modulus"] == 625]
    if len(source) != 1 or source[0].get("odd_prime_affine_elimination") != {
            "exponent": 4, "recipe": "low-carry", "version": 1}:
        raise ValueError("unexpected modulo-625 default")
    source = source[0]
    old = verify_shared_leaf_certificate(source)
    base = construct()
    rank, mask = min((shared_leaf_rank(construct(complement_word=w)), w)
                     for w in old["all_zero_words"])
    point = construct(complement_word=mask)
    if (not mask or point["variables"] != source["variables"] or point["auxiliary_bits"]
            or rank >= shared_leaf_rank(source)):
        raise ValueError("selected zero gauge does not improve the live point")
    _, _, edges = _zero_auxiliary_terms(base["coefficients"], base["variables"])
    floor = max(map(abs, edges.values()))
    if metrics(point)["maxQ"] != floor:
        raise ValueError("the zero-word search failed to reach the gauge-invariant coupling floor")
    point["verification"] = proof = verify_shared_leaf_certificate(point)
    point["independent_substitution_audit"] = audit_substitution(point)
    offset, weights = projected_left_decoder(point)
    if proof["all_zero_words"] != sorted(w ^ mask for w in old["all_zero_words"]):
        raise ValueError("the gauge did not transport the entire known zero graph")
    for word in proof["all_zero_words"]:
        bits = tuple(word >> i & 1 for i in range(point["variables"]))
        original = tuple((word ^ mask) >> i & 1 for i in range(point["variables"]))
        if residues(point, bits) != residues(source, original):
            raise ValueError("the gauge changed an exact decoder label")
        if (offset+sum(v*b for v, b in zip(weights, bits))) % 625 != residues(point, bits)[0]:
            raise ValueError("projected left adapter did not transport")
    point.update(metrics=metrics(point), source="compiler/odd_prime_affine_elimination.py",
                 proof_scope="exact integer pullback, audited off-domain cells, then Boolean gauge",
                 gauge_invariant_coupling_floor=floor)
    bank["entries"] = [point if leaf["modulus"] == 625 else leaf for leaf in bank["entries"]]
    directory = args.output.parent
    rendered = shared_summary(bank)
    atomic_json(directory/"staged_625_catalog.json", bank)
    atomic_text(directory/"staged_625_catalog.txt", rendered)
    out = dict(status="staged", published=False, before_sha256=sha(raw), modulus=625,
               old=metrics(source), new=point["metrics"], searched_zero_words=len(old["all_zero_words"]),
               complement_word=mask, coupling_floor=floor, unit_pairs=proof["unit_pairs"],
               independent_substitution_audit=point["independent_substitution_audit"],
               fingerprint=inverse_leaf_fingerprint(point))
    if args.commit:
        if SHARED_CATALOG.read_bytes() != raw:
            raise ValueError("catalog changed during gauge audit")
        atomic_text(directory/"before_shared_catalog.json", raw.decode("utf-8"))
        atomic_text(directory/"before_shared_catalog.txt", SHARED_CATALOG.with_suffix(".txt").read_text("utf-8"))
        atomic_json(SHARED_CATALOG, bank)
        atomic_text(SHARED_CATALOG.with_suffix(".txt"), rendered)
        out.update(status="published", published=True, after_sha256=sha(SHARED_CATALOG.read_bytes()))
    atomic_json(args.output, out)
    print("MOD625", mask, out["new"], proof["unit_pairs"], flush=True)


if __name__ == "__main__":
    main()

"""Audit and promote the compact cross-digit lift for modulus 343."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.prime_square_cube_lift import construct
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, compile_shared_inverse_leaf, compile_shared_inverse_variant,
    inverse_leaf_fingerprint, metrics, shared_leaf_rank, verify_shared_leaf_certificate,
)
from scripts.admit_anchored_prime_squares import component_cube_audit
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_round244_1024 import shared_summary


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--commit",action="store_true")
    a = p.parse_args()
    if a.output.exists():
        p.error("publication requires a new receipt path")
    raw = SHARED_CATALOG.read_bytes()
    bank = json.loads(raw)
    archive = bank.setdefault("adapter_frontier_variants",[])
    old, = [e for e in bank["entries"] if e["modulus"]==343]
    square = compile_shared_inverse_leaf(49)
    leaf = construct(square)
    score = metrics(leaf)
    if (leaf["modulus"]!=343 or leaf["auxiliary_bits"] or
            leaf["variables"]>4*(343-1).bit_length() or score["maxQ"]>16
            or shared_leaf_rank(leaf)>=shared_leaf_rank(old)):
        raise ValueError("candidate is not a compact improvement")
    proof = verify_shared_leaf_certificate(leaf)
    audit = component_cube_audit(leaf["coefficients"],leaf["variables"],square["variables"],
                                 deadline=time.monotonic()+45)
    if audit["all_zero_words"]!=proof["all_zero_words"] or audit["assignments"]!=1<<leaf["variables"]:
        raise ValueError("independent cube audit did not agree with the typed lift")
    compile_shared_inverse_variant(old)
    old_id = inverse_leaf_fingerprint(old)
    if old_id not in {inverse_leaf_fingerprint(e) for e in archive}:
        archive.append(dict(old,adapter_frontier_note="prior prime cube decoder; verify assembled cost"))
    leaf.update(verification=proof,independent_component_cube_audit=audit,
                metrics=score,source="compiler/prime_square_cube_lift.py")
    bank["entries"] = [leaf if e["modulus"]==343 else e for e in bank["entries"]]
    report = dict(published=False,before_sha256=sha256(raw).hexdigest(),square_parent=inverse_leaf_fingerprint(square),
                  previous=metrics(old),metrics=score,variables=leaf["variables"],unit_pairs=proof["unit_pairs"],
                  fingerprint=inverse_leaf_fingerprint(leaf),preserved_prior_fingerprint=old_id,
                  audit={k:v for k,v in audit.items() if k!="all_zero_words"})
    if a.commit:
        if SHARED_CATALOG.read_bytes()!=raw:
            raise ValueError("catalog changed during the independent audit")
        atomic_text(a.output.parent/"before_prime_cube_catalog.json",raw.decode("utf-8"))
        display = shared_summary(bank)
        atomic_json(SHARED_CATALOG,bank)
        atomic_text(SHARED_CATALOG.with_suffix(".txt"),display)
        report.update(published=True,after_sha256=sha256(SHARED_CATALOG.read_bytes()).hexdigest())
    atomic_json(a.output,report)
    print(leaf["modulus"],leaf["variables"],score,audit["minimum_invalid_energy"],flush=True)


if __name__=="__main__":
    main()

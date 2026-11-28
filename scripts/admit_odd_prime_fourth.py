"""Audit and publish the compact modulo-625 direct and low-coefficient leaves."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from compiler.odd_prime_fourth import audit_local_tables, audit_mixed_cell, construct
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, inverse_leaf_fingerprint, metrics, shared_leaf_rank, verify_shared_leaf_certificate,
)
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_round244_1024 import shared_summary


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--commit", action="store_true")
    args = p.parse_args()
    if args.output.exists():
        p.error("use a fresh publication receipt")
    live = SHARED_CATALOG.read_bytes()
    payload = json.loads(live)
    variants = payload.setdefault("coefficient_frontier_variants", [])
    if any(e["modulus"] == 625 for e in (*payload["entries"], *variants)):
        raise ValueError("refusing to displace an existing modulo-625 point")

    candidates = []
    for layout in ("direct", "carry"):
        leaf = construct(5, layout)
        result = metrics(leaf)
        if (leaf["auxiliary_bits"] or leaf["variables"] > 4*(leaf["modulus"]-1).bit_length()
                or result["maxQ"] > 64):
            raise ValueError("compact integer leaf publication cutoff failed")
        leaf.update(metrics=result, source="compiler/odd_prime_fourth.py",
                    proof_scope="typed zero graph and independent mixed-cell truth tables",
                    verification=verify_shared_leaf_certificate(leaf),
                    independent_atom_audit=audit_local_tables(leaf),
                    independent_mixed_cell_audit=audit_mixed_cell(leaf))
        candidates.append(leaf)
        print("VERIFIED", layout, leaf["variables"], result, leaf["verification"]["unit_pairs"],
              leaf["independent_mixed_cell_audit"]["assignments"], flush=True)
    base, low = sorted(candidates, key=shared_leaf_rank)
    if not (base["variables"] < low["variables"]
            and low["metrics"]["maxQ"] < min(base["metrics"]["maxQ"], 16)):
        raise ValueError("expected a genuinely nondominated lower-coefficient choice")
    payload["entries"].append(base)
    payload["entries"].sort(key=lambda e: e["modulus"])
    variants.append(low)
    variants.sort(key=lambda e: (e["modulus"], shared_leaf_rank(e)))
    target = args.output.parent
    rendered = shared_summary(payload)
    atomic_json(target/"staged_fourth_catalog.json", payload)
    atomic_text(target/"staged_fourth_catalog.txt", rendered)
    report = dict(status="staged", published=False, before_sha256=digest(live),
                  existing_entries_unchanged=True,
                  records=[{**{k: a[k] for k in ("modulus", "variables", "metrics",
                                                   "odd_prime_fourth", "verification",
                                                   "independent_atom_audit",
                                                   "independent_mixed_cell_audit")},
                            "fingerprint": inverse_leaf_fingerprint(a)}
                           for a in candidates])
    if args.commit:
        if SHARED_CATALOG.read_bytes() != live:
            raise ValueError("live catalog changed during audits")
        atomic_text(target/"before_shared_catalog.json", live.decode("utf-8"))
        atomic_text(target/"before_shared_catalog.txt", SHARED_CATALOG.with_suffix(".txt").read_text("utf-8"))
        atomic_json(SHARED_CATALOG, payload)
        atomic_text(SHARED_CATALOG.with_suffix(".txt"), rendered)
        report.update(status="published", published=True, after_sha256=digest(SHARED_CATALOG.read_bytes()))
    atomic_json(args.output, report)


if __name__ == "__main__":
    main()

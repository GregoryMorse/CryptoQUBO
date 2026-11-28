"""Publish the verified 625 quotient; archive (do not promote) 3125 prototypes."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from compiler.odd_prime_affine_elimination import audit_substitution, construct
from compiler.odd_prime_fourth import audit_local_tables, audit_mixed_cell, construct_fifth
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, inverse_leaf_fingerprint, metrics, shared_leaf_rank, verify_shared_leaf_certificate,
)
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_round244_1024 import shared_summary


def audit(leaf):
    leaf["metrics"] = metrics(leaf)
    leaf["verification"] = verify_shared_leaf_certificate(leaf)
    if "odd_prime_affine_elimination" in leaf:
        leaf["independent_substitution_audit"] = audit_substitution(leaf)
    else:
        leaf["independent_atom_audit"] = audit_local_tables(leaf)
        leaf["independent_cell_audits"] = [audit_mixed_cell(leaf, j) for j in range(2)]
    print(leaf["modulus"], leaf["variables"], leaf["auxiliary_bits"], leaf["metrics"]["maxQ"],
          leaf["verification"]["unit_pairs"], flush=True)
    return leaf


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--commit", action="store_true")
    args = p.parse_args()
    if args.output.exists():
        p.error("fresh receipt required")
    location = args.output.parent
    data = SHARED_CATALOG.read_bytes()
    catalog = json.loads(data)
    live = [e for e in catalog["entries"] if e["modulus"] == 625]
    existing = [e for e in catalog["coefficient_frontier_variants"] if e["modulus"] == 625]
    point = audit(construct(4, "low-carry"))
    point.update(source="compiler/odd_prime_affine_elimination.py",
                 proof_scope="exact integer pullback and independently audited off-domain cells")
    if len(live) != 1 or live[0].get("odd_prime_fourth", {}).get("layout") != "direct":
        raise ValueError("unexpected live 625 default; refusing an unscoped replacement")
    if (point["auxiliary_bits"] or not all(
            shared_leaf_rank(point) < shared_leaf_rank(e) and
            point["metrics"]["maxQ"] <= metrics(e)["maxQ"] and
            point["variables"] <= e["variables"] for e in (*live, *existing))):
        raise ValueError("new point must dominate both live core choices")
    archive = [audit(construct_fifth(layout)) for layout in ("direct", "carry")]
    archive += [audit(construct(5, recipe)) for recipe in ("low-carry", "direct-last", "direct")]
    if any(e["variables"] <= 4 * (e["modulus"]-1).bit_length() for e in archive):
        raise ValueError("a new compact fifth-power point needs a separate publication audit")
    research = location / "stage3125.json"
    atomic_json(research, dict(published=False, scope="verified prototypes above the 48-variable cutoff",
                               leaf_catalog_max_variables=48, entries=archive))
    catalog["entries"] = [point if e["modulus"] == 625 else e for e in catalog["entries"]]
    catalog["coefficient_frontier_variants"] = [e for e in catalog["coefficient_frontier_variants"]
                                                 if e["modulus"] != 625]
    rendered = shared_summary(catalog)
    atomic_json(location/"staged_625_catalog.json", catalog)
    atomic_text(location/"staged_625_catalog.txt", rendered)
    report = dict(status="staged", published=False, before_sha256=sha(data),
                  modulus=625, prototype_sha256=sha(research.read_bytes()),
                  removed_from_live=[inverse_leaf_fingerprint(e) for e in (*live, *existing)],
                  admitted=inverse_leaf_fingerprint(point), metrics=point["metrics"],
                  independent_substitution_audit=point["independent_substitution_audit"])
    if args.commit:
        if SHARED_CATALOG.read_bytes() != data:
            raise ValueError("live catalog changed during the verification")
        atomic_text(location/"before_shared_catalog.json", data.decode("utf-8"))
        atomic_text(location/"before_shared_catalog.txt", SHARED_CATALOG.with_suffix(".txt").read_text("utf-8"))
        atomic_json(SHARED_CATALOG, catalog)
        atomic_text(SHARED_CATALOG.with_suffix(".txt"), rendered)
        report.update(status="published", published=True, after_sha256=sha(SHARED_CATALOG.read_bytes()))
    atomic_json(args.output, report)


if __name__ == "__main__":
    main()

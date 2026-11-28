"""Readmit independently audited historical leaves to the adapter-only menu."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, compile_shared_inverse_variant, inverse_leaf_fingerprint, metrics, shared_leaf_rank,
)
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_round244_1024 import shared_summary


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("archive",type=Path)
    ap.add_argument("publication",type=Path)
    ap.add_argument("output",type=Path)
    ap.add_argument("--moduli",nargs="+",type=int,required=True)
    ap.add_argument("--commit",action="store_true")
    a = ap.parse_args()
    if a.output.exists() or len(set(a.moduli))!=len(a.moduli):
        ap.error("fresh output and distinct moduli required")
    old_raw = a.archive.read_bytes()
    report = json.loads(a.publication.read_bytes())
    if not report["published"] or sha(old_raw)!=report["before_sha256"]:
        raise ValueError("archive is not the audited pre-publication snapshot")
    before = SHARED_CATALOG.read_bytes()
    bank = json.loads(before)
    old = {r["modulus"]:r for r in json.loads(old_raw)["entries"]}
    current = {r["modulus"]:r for r in bank["entries"]}
    changes = {r["modulus"]:r for r in report["records"]}
    variants = bank.setdefault("adapter_frontier_variants",[])
    ids = {inverse_leaf_fingerprint(r) for r in variants}
    records = []
    for m in sorted(a.moduli):
        known, chosen = old[m], current[m]
        if (inverse_leaf_fingerprint(chosen)!=changes[m]["fingerprint"]
                or shared_leaf_rank(known)<=shared_leaf_rank(chosen)
                or known["target"]!=1 or known["auxiliary_bits"]):
            raise ValueError("missing audited improvement or noncanonical historical chart")
        old_proof = compile_shared_inverse_variant(known)["verification"]
        new_proof = compile_shared_inverse_variant(chosen)["verification"]
        if old_proof["unit_pairs"]!=new_proof["unit_pairs"]:
            raise ValueError("archived chart covers a different domain")
        f = inverse_leaf_fingerprint(known)
        if f in ids:
            raise ValueError("adapter variant already present")
        variants.append(known | {"adapter_frontier_origin":str(a.archive.as_posix()),
                                 "adapter_frontier_note":"historical decoder for full adapter pricing"})
        ids.add(f)
        records.append(dict(modulus=m, fingerprint=f, archived=metrics(known),
                            default=metrics(chosen), verified_unit_pairs=old_proof["unit_pairs"]))
    receipt = dict(published=False,before_sha256=sha(before),archive_sha256=sha(old_raw),records=records)
    if a.commit:
        if SHARED_CATALOG.read_bytes()!=before:
            raise ValueError("live shared catalog changed during admission")
        atomic_text(a.output.parent/"before_adapter_frontier.json",before.decode("utf-8"))
        rendered = shared_summary(bank)
        atomic_json(SHARED_CATALOG,bank)
        atomic_text(SHARED_CATALOG.with_suffix(".txt"),rendered)
        receipt.update(published=True,after_sha256=sha(SHARED_CATALOG.read_bytes()))
    atomic_json(a.output,receipt)
    print([(r["modulus"],r["fingerprint"][:12]) for r in records],flush=True)


if __name__ == "__main__":
    main()

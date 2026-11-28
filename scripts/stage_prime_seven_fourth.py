"""Independently audit a modulo-2401 prototype and optionally publish it."""

import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.prime_seven_fourth import construct, projected_left_decoder
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, SHARED_MAXQ2_CATALOG, inverse_leaf_fingerprint, metrics, residues, scaled_target,
    verify_shared_leaf_certificate,
)
from scripts.admit_anchored_prime_squares import component_cube_audit
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_round244_1024 import shared_summary


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--version",type=int,choices=range(2,13),default=4)
    p.add_argument("--commit",action="store_true")
    a = p.parse_args()
    if a.output.exists():
        p.error("use a fresh receipt path")
    catalogs = (SHARED_CATALOG, SHARED_MAXQ2_CATALOG)
    originals = {cat.name:cat.read_bytes() for cat in catalogs}
    hashes = {name:hashlib.sha256(raw).hexdigest() for name,raw in originals.items()}
    txt = SHARED_CATALOG.with_suffix(".txt")
    old_txt = txt.read_bytes()
    deadline = time.monotonic()+90
    leaf = construct(a.version)
    proof = verify_shared_leaf_certificate(leaf,deadline=deadline)
    cube = (proof if "assignments" in proof else
            component_cube_audit(leaf["coefficients"],leaf["variables"],
                                 14 if a.version == 2 else 15,deadline=deadline))
    if proof["all_zero_words"] != cube["all_zero_words"]:
        raise AssertionError("independent coefficient audit changed the zero graph")
    leaf["verification"] = proof
    off,weights = projected_left_decoder(leaf)
    target2 = scaled_target(leaf,2)
    for word in cube["all_zero_words"]:
        state = tuple(word>>i&1 for i in range(leaf["variables"]))
        x,y = residues(target2,state)
        if (x*y%leaf["modulus"]!=2 or
                (off+sum(w*b for w,b in zip(weights,state)))%leaf["modulus"]!=x):
            raise AssertionError("projected or scaled affine decoder changed an inverse")
    leaf.update(metrics=metrics(leaf),source="compiler/prime_seven_fourth.py",
                independent_component_audit={k:v for k,v in cube.items()
                                             if k not in ("all_zero_words","witnesses")},
                live_catalog_sha256=hashes,admission_status="staged",
                projected_left_assignments=len(cube["all_zero_words"]))
    if any(hashlib.sha256(cat.read_bytes()).hexdigest()!=hashes[cat.name] for cat in catalogs):
        raise ValueError("live catalog changed during staging")
    if a.commit:
        if (leaf["auxiliary_bits"] or leaf["variables"]>4*(leaf["modulus"]-1).bit_length()
                or leaf["metrics"]["maxQ"]>64):
            raise ValueError("catalog admission needs a compact bounded leaf without hidden auxiliaries")
        before = originals[SHARED_CATALOG.name]
        bank = json.loads(before)
        if any(r["modulus"]==leaf["modulus"] for r in bank["entries"]):
            raise ValueError("will not overwrite a live default")
        if txt.read_bytes()!=old_txt:
            raise ValueError("catalog summary changed during verification")
        leaf["admission_status"] = "published"
        bank["entries"].append(leaf)
        bank["entries"].sort(key=lambda r:r["modulus"])
        summary = shared_summary(bank)
        backup = a.output.parent
        atomic_text(backup/"before_shared_catalog.json",before.decode("utf-8"))
        atomic_text(backup/"before_shared_catalog.txt",old_txt.decode("utf-8"))
        atomic_json(SHARED_CATALOG,bank)
        atomic_text(txt,summary)
        atomic_json(a.output,dict(published=True,before_sha256=hashes[SHARED_CATALOG.name],
                                  after_sha256=hashlib.sha256(SHARED_CATALOG.read_bytes()).hexdigest(),
                                  fingerprint=inverse_leaf_fingerprint(leaf),record=leaf))
    else:
        atomic_json(a.output,[leaf])
    print(a.version,leaf["variables"],leaf["auxiliary_bits"],leaf["metrics"]["maxQ"],
          proof["unit_pairs"],len(cube["all_zero_words"]),flush=True)


if __name__ == "__main__":
    main()

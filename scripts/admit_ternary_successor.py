"""Independently verify and admit the compact ternary successor candidate."""

import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.ternary_successor_lift import construct, projected_left_decoder
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, compile_shared_inverse_variant, inverse_leaf_fingerprint,
    metrics, residues, shared_leaf_rank, verify_shared_leaf_certificate,
)
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_round244_1024 import shared_summary


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def audit(leaf):
    score = metrics(leaf)
    m = leaf["modulus"]
    if leaf["auxiliary_bits"] or leaf["variables"]>4*(m-1).bit_length() or score["maxQ"]>64:
        raise ValueError("compact zero-hidden-auxiliary admission criteria not met")
    proof = verify_shared_leaf_certificate(leaf,deadline=time.monotonic()+90)
    leaf.update(metrics=score,verification=proof,source="compiler/ternary_successor_lift.py",
                proof_scope="complete parent cube and independent finite-difference local penalties")
    scaled = compile_shared_inverse_variant(leaf,2,coefficient_cap=64)
    offset,weights = projected_left_decoder(scaled)
    for word in proof["all_zero_words"]:
        bits = tuple(word>>i&1 for i in range(leaf["variables"]))
        x,y = residues(scaled,bits)
        if x*y%m!=2 or (offset+sum(w*b for w,b in zip(weights,bits)))%m!=x:
            raise ValueError("target-scaled decoder changed the successor zero graph")
    return score,proof


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("candidate",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--commit",action="store_true")
    p.add_argument("--version",type=int,choices=(1,2),default=1)
    p.add_argument("--unary-frontier",action="store_true")
    a = p.parse_args()
    if a.output.exists():
        p.error("use a fresh publication receipt")
    if a.unary_frontier and a.version!=2:
        p.error("the unary frontier accompanies the compact profile")
    txt = SHARED_CATALOG.with_suffix(".txt")
    before,text = SHARED_CATALOG.read_bytes(),txt.read_bytes()
    payload = json.loads(before)
    proposal = json.loads(a.candidate.read_bytes())
    parent = next(e for e in payload["entries"] if e["modulus"]==proposal["parent_modulus"])
    if inverse_leaf_fingerprint(parent)!=proposal["parent_fingerprint"]:
        raise ValueError("parent coordinate labels changed since the correction fit")
    leaf = construct(parent,proposal["linear"],proposal["terms"],version=a.version)
    m = leaf["modulus"]
    old = next((e for e in payload["entries"] if e["modulus"]==m),None)
    if old and (a.version!=2 or old.get("ternary_successor",{}).get("version")!=1
                or shared_leaf_rank(leaf)>=shared_leaf_rank(old)):
        raise ValueError("will only replace the gate version with a verified improvement")
    if (m!=proposal["modulus"] or leaf["variables"]>proposal["variables"] or leaf["auxiliary_bits"]
            or a.version==1 and leaf["variables"]!=proposal["variables"]):
        raise ValueError("compact zero-hidden-auxiliary admission criteria not met")
    score,proof = audit(leaf)
    frontier = []
    if a.unary_frontier:
        row = construct(parent,proposal["linear"],proposal["terms"],version=3,
                        order_strength=5,complement_word=137439035452)
        cm,_ = audit(row)
        if not (row["variables"]>leaf["variables"] and cm["maxQ"]<score["maxQ"]):
            raise ValueError("unary variant is not a different Pareto point")
        frontier = [row]
    if old and metrics(old)["maxQ"] < score["maxQ"]:
        if not any(e["variables"]<=old["variables"]
                   and metrics(e)["maxQ"]<=metrics(old)["maxQ"] for e in frontier):
            frontier.append(old)

    report = dict(published=False,before_sha256=sha(before),modulus=m,
                  variables=leaf["variables"],metrics=score,verification=proof,
                  candidate_sha256=sha(a.candidate.read_bytes()),
                  parent_fingerprint=proposal["parent_fingerprint"],
                  fingerprint=inverse_leaf_fingerprint(leaf),version=a.version,
                  scaled_target2_verified=True,projected_left_verified=True)
    report["coefficient_frontier"] = [
        dict(variables=e["variables"],metrics=e["metrics"],verification=e["verification"],
             fingerprint=inverse_leaf_fingerprint(e)) for e in frontier
    ]
    if a.commit:
        if SHARED_CATALOG.read_bytes()!=before or txt.read_bytes()!=text:
            raise ValueError("live catalog changed while verifying candidate")
        if old:
            payload["entries"].remove(old)
        variants = payload.setdefault("coefficient_frontier_variants",[])
        variants.extend(frontier)
        variants.sort(key=lambda e:(e["modulus"],shared_leaf_rank(e)))
        payload["entries"].append(leaf)
        payload["entries"].sort(key=lambda e:e["modulus"])
        rendered = shared_summary(payload)
        atomic_text(a.output.parent/"before_shared_catalog.json",before.decode("utf-8"))
        atomic_text(a.output.parent/"before_shared_catalog.txt",text.decode("utf-8"))
        atomic_json(SHARED_CATALOG,payload)
        atomic_text(txt,rendered)
        report.update(published=True,after_sha256=sha(SHARED_CATALOG.read_bytes()))
    else:
        name = "staged_ternary_successor.json" if a.version==1 else "staged_ternary_collective.json"
        atomic_json(a.output.parent/name,[leaf,*frontier])
    atomic_json(a.output,report)
    print("PUBLISHED" if a.commit else "STAGED",m,leaf["variables"],score,
          proof["unit_pairs"],len(proof["all_zero_words"]),flush=True)


if __name__=="__main__":
    main()

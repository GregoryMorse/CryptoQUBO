"""Verify and publish finite shifted ternary inverse leaves."""

import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.ternary_shifted_series import construct
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, SHARED_MAXQ2_CATALOG, compile_shared_inverse_variant,
    inverse_leaf_fingerprint, metrics, residues, shared_leaf_rank, verify_shared_leaf_certificate,
)
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_round244_1024 import shared_summary

# Selected among the verified zero words by raw cap, NNZ, L1 then word.
# Construction and replay need no optimizer or search.
GAUGES = {7:450617419,8:117498151243,9:3780043062773035}
MIDPOINT_GAUGES = {7:225304651,8:117498151243,9:1890021229331755}
RECYCLED_GAUGES = {5:2563,6:92243,7:112058443,8:29355376971,
                   9:236252041188651,10:492822925103682859}
ORIENTED_GAUGES = {5:2051,6:125011,7:43376715,8:12225839435,9:236254188672299,
                   10:3665595064687709489}
# Verified rank improvements in the one-bit neighborhoods of the earlier
# complete zero charts. The fixed signed graph is unchanged.
ORIENTED_REGAUGES = {5:3147,6:90320,7:45474895,8:51716953936,9:77902423668057}


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--commit",action="store_true")
    group = p.add_mutually_exclusive_group()
    group.add_argument("--midpoint",action="store_true",help="admit the finite balanced-decoder refinement")
    group.add_argument("--recycled",action="store_true",help="admit the combined-readout cell refinement")
    group.add_argument("--oriented",action="store_true",help="admit orientation-balanced combined-readout cells")
    group.add_argument("--regauge",action="store_true",help="admit strict same-graph complement improvements")
    p.add_argument("--exponents",type=int,nargs="+",help="optionally publish only a subset of the preset widths")
    a = p.parse_args()
    if a.output.exists():
        p.error("use a fresh receipt")
    summary = SHARED_CATALOG.with_suffix(".txt")
    catalog,old_text,old_q2 = (f.read_bytes() for f in (SHARED_CATALOG,summary,SHARED_MAXQ2_CATALOG))
    bank = json.loads(catalog)
    out = []
    version,gauges = ((4,ORIENTED_REGAUGES) if a.regauge else (4,ORIENTED_GAUGES) if a.oriented else
                      (3,RECYCLED_GAUGES) if a.recycled else
                      (2,MIDPOINT_GAUGES) if a.midpoint else (1,GAUGES))
    if a.exponents is not None:
        if not set(a.exponents)<=gauges.keys():
            p.error("all requested exponents must have an eligible preset")
        gauges = {i:w for i,w in gauges.items() if i in a.exponents}
    for exponent,gauge in gauges.items():
        leaf = construct(exponent,complement_word=gauge,version=version)
        m,n = leaf["modulus"],leaf["variables"]
        score = metrics(leaf)
        if (leaf["auxiliary_bits"] or n>4*(m-1).bit_length()
                or score["maxQ"]>16 or score["maxh"]!=0):
            raise ValueError("shifted-series admission criteria failed")
        proof = verify_shared_leaf_certificate(leaf,deadline=time.monotonic()+60)
        scaled = compile_shared_inverse_variant(leaf,2,coefficient_cap=16)
        for w in proof["all_zero_words"]:
            x,y = residues(scaled,tuple(w>>i&1 for i in range(n)))
            if x*y%m!=2:
                raise ValueError("unit scaling changed the inverse zero graph")
        leaf.update(metrics=score,verification=proof,source="compiler/ternary_shifted_series.py",
                    proof_scope="integer trit-ring inverse and full-cube literal cell factorization")
        out.append(leaf)
        print(m,n,score["maxQ"],proof["unit_pairs"],flush=True)
    report = dict(published=False,before_sha256=sha(catalog),
                  before_maxq2_sha256=sha(old_q2),records=out)
    if a.commit:
        if (SHARED_CATALOG.read_bytes(),summary.read_bytes(),SHARED_MAXQ2_CATALOG.read_bytes())!=(
                catalog,old_text,old_q2):
            raise ValueError("catalog changed during independent verification")
        retired = []
        for leaf in out:
            m = leaf["modulus"]
            old = next((e for e in bank["entries"] if e["modulus"]==m),None)
            if old:
                rank,prev = shared_leaf_rank(leaf),shared_leaf_rank(old)
                more_shared = leaf["metrics"]["shared_decoder_ports"]>metrics(old)["shared_decoder_ports"]
                if a.regauge:
                    q = _zero_auxiliary_terms(leaf['coefficients'],leaf['variables'])[2]
                    old_q = _zero_auxiliary_terms(old['coefficients'],old['variables'])[2]
                    permitted = (old.get('ternary_shifted_series',{}).get('version')==4
                                 and old['variables']==leaf['variables'] and rank<prev
                                 and {k:abs(v) for k,v in old_q.items()}=={k:abs(v) for k,v in q.items()})
                elif a.oriented:
                    permitted = (old.get("ternary_shifted_series",{}).get("version")==3
                                 and old["variables"]==leaf["variables"] and rank<prev)
                elif a.recycled:
                    permitted = (m in {3**i for i in gauges}
                                 and old.get("ternary_shifted_series",{}).get("version")!=3
                                 and rank<prev)
                elif a.midpoint:
                    permitted = (old.get("ternary_shifted_series",{}).get("version")==1
                                 and (rank<prev or rank==prev and more_shared))
                else:
                    permitted = m==2187 and rank<prev
                if not permitted:
                    raise ValueError("refusing an unrequested catalog displacement")
                bank["entries"].remove(old)
                retired.append(old)
            bank["entries"].append(leaf)
            variants = bank.get("coefficient_frontier_variants",[])
            for row in list(variants):
                if (row["modulus"]==m and row["variables"]>=leaf["variables"]
                        and metrics(row)["maxQ"]>=leaf["metrics"]["maxQ"]):
                    variants.remove(row)
                    retired.append(row)
        variants = bank.setdefault("adapter_frontier_variants",[])
        fingerprints = {inverse_leaf_fingerprint(e) for e in variants}
        variants.extend(e for e in retired if inverse_leaf_fingerprint(e) not in fingerprints)
        bank["entries"].sort(key=lambda e:e["modulus"])
        variants.sort(key=lambda e:(e["modulus"],shared_leaf_rank(e)))
        rendered = shared_summary(bank)
        atomic_text(a.output.parent/"before_shared_catalog.json",catalog.decode("utf-8"))
        atomic_text(a.output.parent/"before_shared_catalog.txt",old_text.decode("utf-8"))
        atomic_json(SHARED_CATALOG,bank)
        atomic_text(summary,rendered)
        report.update(published=True,after_sha256=sha(SHARED_CATALOG.read_bytes()),
                      preserved_adapter_fingerprints=[inverse_leaf_fingerprint(e) for e in retired])
    atomic_json(a.output,report)


if __name__=="__main__":
    main()

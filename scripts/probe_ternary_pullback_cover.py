"""Compare a compact ternary pullback on a saved, unchanged CRT cover."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.ternary_collective_pullback import construct
from compiler.ternary_successor_lift import construct as collective
from sat_qubo.shared_crt_joint import Choice, JointCatalogCompiler, _price
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, SHARED_MAXQ2_CATALOG, compile_shared_inverse_leaf,
    compile_shared_inverse_variant, inverse_leaf_fingerprint, metrics, residues, scaled_target,
)
from scripts.benchmark_factoring_qubos import deterministic_prime_pair
from scripts.benchmark_joint_crt_cover import summarize
from scripts.polish_streaming_fixed_leaf import atomic_json


def hashes():
    return {p.name:hashlib.sha256(p.read_bytes()).hexdigest()
            for p in (SHARED_CATALOG,SHARED_MAXQ2_CATALOG)}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("reference",type=Path)
    ap.add_argument("output",type=Path)
    a = ap.parse_args()
    if a.output.exists():
        ap.error("use a fresh receipt")
    ref = json.loads(a.reference.read_bytes())
    before = hashes()
    if before!=ref["catalog_sha256"]:
        raise ValueError("old reference needs the same live catalog")
    record, = ref["records"]
    r = record["joint"]
    bits,cap = record["bits"],ref["coefficient_cap"]
    left,right = deterministic_prime_pair(bits,ref["seed"])
    if left*right!=record["target"]:
        raise ValueError("the saved target changed")
    old = compile_shared_inverse_leaf(2187,coefficient_cap=cap)
    spec = old["ternary_successor"]
    base = collective(spec["parent"],spec["linear"],spec["terms"],
                      version=spec["version"],order_strength=spec.get("order_strength",9))
    canonical = construct(base)
    leaf = compile_shared_inverse_variant(canonical,coefficient_cap=cap)
    if leaf["auxiliary_bits"] or leaf["variables"]!=old["variables"]-1:
        raise ValueError("pullback is not a one-coordinate reduction")
    fresh = scaled_target(leaf,2)
    for w in leaf["verification"]["all_zero_words"]:
        x,y = residues(fresh,tuple(w>>i&1 for i in range(leaf["variables"])))
        if x*y%2187!=2:
            raise ValueError("target-scaling check failed")
    leaf.update(metrics=metrics(leaf),source="compiler/ternary_collective_pullback.py")
    atomic_json(a.output.with_name(a.output.stem+"_leaf.json"),[leaf])

    def loader(modulus,*,coefficient_cap):
        if modulus!=2187:
            return compile_shared_inverse_leaf(modulus,coefficient_cap=coefficient_cap)
        if leaf["metrics"]["maxQ"]>coefficient_cap:
            raise ValueError("pullback does not meet local budget")
        return leaf

    runner = JointCatalogCompiler(left*right,left.bit_length(),right.bit_length(),coefficient_cap=cap,
                                  binding=ref["binding"],fold_backend=ref["fold_backend"],
                                  direct_degree=ref["direct_degree"],direct_dyadic=ref["direct_dyadic"],
                                  project_decoder_relations=ref["project_decoder_relations"],
                                  unit_loader=loader)
    blocks = [Choice(**(b|{"moduli":tuple(b["moduli"])})) for b in r["blocks"]]
    i, = [i for i,b in enumerate(blocks) if 2187 in b.moduli]
    b = blocks[i]
    if b.moduli!=(2187,) or b.stride or b.build_cap or b.leaf_variants:
        raise ValueError("expected a native singleton for this matched replay")
    model,meta = runner.build_block((2187,))
    price = _price(model,meta,0,b.sign,b.layout)
    blocks[i] = price
    score = dict(r["score"],variables=r["logical_variables"]+price.variables-b.variables)
    now = summarize(runner,blocks,score,left,right)
    if tuple(now["moduli"])!=tuple(r["moduli"]) or hashes()!=before:
        raise ValueError("matched cover or live catalog changed")
    atomic_json(a.output,dict(bits=bits,cap=cap,reference=a.reference.as_posix(),source_hashes=before,
                              prior_variables=r["logical_variables"],prior_couplers=r["logical_couplers"],
                              prior_fingerprint=inverse_leaf_fingerprint(old),
                              fingerprint=inverse_leaf_fingerprint(leaf),result=now))
    print(bits,cap,leaf["variables"],r["logical_variables"],now["logical_variables"],
          r["logical_couplers"],now["logical_couplers"],flush=True)


if __name__=="__main__":
    main()

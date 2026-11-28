"""Test verified over-budget prototype leaves without changing the live catalog."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from sat_qubo.shared_crt_joint import JointCatalogCompiler, choose_joint_cover
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, SHARED_MAXQ2_CATALOG, compile_shared_inverse_leaf, metrics,
    scaled_target, verify_shared_leaf_certificate,
)
from scripts.benchmark_factoring_qubos import deterministic_prime_pair
from scripts.benchmark_joint_crt_cover import summarize
from scripts.polish_streaming_fixed_leaf import atomic_json


def maximum_cover(inventory):
    best = {}
    for m,p in inventory.items():
        best[p] = max(best.get(p,1),m)
    return math.prod(best.values())


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("staged",type=Path)
    a.add_argument("output",type=Path)
    a.add_argument("--bits",type=int,required=True)
    a.add_argument("--cap",type=int,required=True)
    args = a.parse_args()
    if args.output.exists() or not 32<=args.bits<=140 or not 9<=args.cap<=64:
        a.error("use a fresh output and bounded width and cap")
    raw = args.staged.read_bytes()
    snapshots = {p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                 for p in (SHARED_CATALOG,SHARED_MAXQ2_CATALOG)}
    left,right = deterministic_prime_pair(args.bits,0xC0DEC0DE)
    staged = {}
    bases = {}
    for row in json.loads(raw):
        m = row["modulus"]
        if "prime_square_parent" in row:
            src = row["prime_square_parent"]["parent"]["modulus"]
            expected = src**2
        elif "odd_prime_fourth" in row:
            src = row["odd_prime_fourth"]["prime"]
            expected = src**4
        else:
            raise ValueError("unrecognized staged prime-power proof")
        if (m!=expected or m in staged or row["auxiliary_bits"] or metrics(row)["maxQ"]>args.cap
                or math.gcd(m,left*right)!=1):
            raise ValueError("invalid staged prime-power overlay")
        leaf = dict(row, verification=verify_shared_leaf_certificate(row))
        staged[m] = leaf
        bases[m] = src

    def loader(m,target=1,*,coefficient_cap=None):
        leaf = staged.get(m)
        if leaf is None:
            return compile_shared_inverse_leaf(m,target,coefficient_cap=coefficient_cap)
        if coefficient_cap is not None and metrics(leaf)["maxQ"]>coefficient_cap:
            raise ValueError("staged leaf beyond requested cap")
        return scaled_target(leaf,target)

    runner = JointCatalogCompiler(left*right,left.bit_length(),right.bit_length(),
                                  coefficient_cap=args.cap,fold_backend="literal-sum",
                                  direct_dyadic=True,project_decoder_relations=True,
                                  unit_loader=loader)
    baseline = maximum_cover(runner.inventory)
    if set(staged)&set(runner.inventory):
        raise ValueError("staged overlay must only add inactive moduli")
    runner.inventory.update(bases)
    single,packets,_ = runner.price(packet_limit=8,mixed_limit=12,focus_cover=True)
    selection,score = choose_joint_cover((*single,*packets),runner.inventory,runner.needed)
    result = summarize(runner,selection,score,left,right)
    if (not result["zero_energy_witness"]
            or any(hashlib.sha256(p.read_bytes()).hexdigest()!=snapshots[p.name]
                   for p in (SHARED_CATALOG,SHARED_MAXQ2_CATALOG))):
        raise ValueError("invalid replay or live catalog changed")
    receipt = dict(bits=args.bits,cap=args.cap,needed=runner.needed,
                   live_catalog_sha256=snapshots,staged_catalog_sha256=hashlib.sha256(raw).hexdigest(),
                   live_has_enough_modulus_product=baseline>=runner.needed,
                   live_maximum_product=baseline,overlay_maximum_product=maximum_cover(runner.inventory),
                   used_staged=sorted(set(result["moduli"])&set(staged)),
                   result=result,sampling_submitted=False)
    atomic_json(args.output,receipt)
    print(args.bits,args.cap,receipt["used_staged"],result["logical_variables"],
          result["logical_couplers"],max(result["maximum_abs_h"],result["maximum_abs_j"]),
          flush=True)


if __name__=="__main__":
    main()

"""Replay a retained joint CRT plan by pinning changed native inverse leaves."""

import argparse
from dataclasses import replace
from hashlib import sha256
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from sat_qubo.shared_crt_joint import Choice, JointCatalogCompiler
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, SHARED_MAXQ2_CATALOG, compile_shared_inverse_leaf,
    inverse_leaf_fingerprint, shared_leaf_rank,
)
from scripts.benchmark_factoring_qubos import deterministic_prime_pair
from scripts.benchmark_joint_crt_cover import summarize
from scripts.polish_streaming_fixed_leaf import atomic_json


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def population(bank):
    return (*bank["entries"],*bank.get("coefficient_frontier_variants",()))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("reference",type=Path)
    ap.add_argument("old_catalog",type=Path)
    ap.add_argument("output",type=Path)
    ap.add_argument("--bits",type=int,required=True)
    a = ap.parse_args()
    if a.output.exists():
        ap.error("fresh output required")
    ref = json.loads(a.reference.read_bytes())
    hashes = {SHARED_CATALOG.name:digest(a.old_catalog),SHARED_MAXQ2_CATALOG.name:digest(SHARED_MAXQ2_CATALOG)}
    if hashes!=ref["catalog_sha256"]:
        raise ValueError("the original catalog/profile snapshot does not match")
    before = {p.name:digest(p) for p in (SHARED_CATALOG,SHARED_MAXQ2_CATALOG)}
    pool = (*population(json.loads(a.old_catalog.read_bytes())),
            *population(json.loads(SHARED_MAXQ2_CATALOG.read_bytes())))
    raw, = [r for r in ref["records"] if r["bits"]==a.bits]
    old = raw["joint"]
    cap = raw.get("cap",ref["coefficient_cap"])
    l,r = deterministic_prime_pair(a.bits,ref["seed"])
    if l*r!=raw["target"]:
        raise ValueError("target seed changed")
    runner = JointCatalogCompiler(l*r,l.bit_length(),r.bit_length(),coefficient_cap=cap,
                                  binding=ref["binding"],fold_backend=ref["fold_backend"],
                                  direct_degree=ref["direct_degree"],direct_dyadic=ref["direct_dyadic"],
                                  project_decoder_relations=ref["project_decoder_relations"])
    choices = []
    for block in old["blocks"]:
        choice = Choice(**(block|{"moduli":tuple(block["moduli"])}))
        variants = dict(choice.leaf_variants)
        block_cap = choice.build_cap or cap
        for m in choice.moduli:
            if m in variants:
                continue
            rows = [z for z in pool if z["modulus"]==m and max(map(abs,z["coefficients"]))<=block_cap]
            earlier = inverse_leaf_fingerprint(min(rows,key=shared_leaf_rank))
            current = inverse_leaf_fingerprint(compile_shared_inverse_leaf(m,coefficient_cap=block_cap))
            if earlier!=current:
                if runner.direct_dyadic and not m&(m-1):
                    raise ValueError("a changed default dyadic controller needs explicit replay")
                variants[m] = earlier
        choices.append(replace(choice,leaf_variants=tuple(sorted(variants.items()))))
    now = summarize(runner,choices,old["score"],l,r)
    keys = ("moduli","lcm","logical_variables","logical_couplers","logical_linear_nonzeros",
            "maximum_abs_h","maximum_abs_j","logical_maximum_degree")
    for k in keys:
        if (tuple(now[k]) if k=="moduli" else now[k])!=(tuple(old[k]) if k=="moduli" else old[k]):
            raise ValueError(f"archived build changed {k}")
    if now["lcm"]<runner.needed or not now["zero_energy_witness"]:
        raise ValueError("archived cover did not certify the complete factor box")
    if {p.name:digest(p) for p in (SHARED_CATALOG,SHARED_MAXQ2_CATALOG)}!=before:
        raise ValueError("live snapshot changed during archived replay")
    record = dict(bits=a.bits,cap=cap,target=math.prod((l,r)),status="verified",joint=now)
    out = {k:ref[k] for k in ("binding","fold_backend","direct_degree","direct_dyadic",
                             "project_decoder_relations","seed","coefficient_cap")}
    out.update(records=[record],catalog_sha256=before,prior_catalog_sha256=hashes,
               reference=str(a.reference.as_posix()),sampling_submitted=False)
    atomic_json(a.output,out)
    print(a.bits,now["logical_variables"],now["logical_couplers"],
          [(m,f[:12]) for z in choices for m,f in z.leaf_variants],flush=True)


if __name__=="__main__":
    main()

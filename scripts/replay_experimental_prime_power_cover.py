"""Replay a frozen CRT cover with independently verified experimental prime powers."""

import argparse
from dataclasses import replace
import hashlib
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.ternary_shifted_series import construct
from sat_qubo.shared_crt_joint import Choice, JointCatalogCompiler, _price, choose_joint_cover
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, SHARED_MAXQ2_CATALOG, compile_shared_inverse_leaf,
    compile_shared_inverse_variant, inverse_leaf_fingerprint, metrics,
)
from scripts.benchmark_factoring_qubos import deterministic_prime_pair
from scripts.benchmark_joint_crt_cover import summarize
from scripts.polish_streaming_fixed_leaf import atomic_json


def snapshot():
    return {p.name:hashlib.sha256(p.read_bytes()).hexdigest()
            for p in (SHARED_CATALOG,SHARED_MAXQ2_CATALOG)}


def replay(output, anchor, dyadic_certificate, *, bits, cap):
    before = snapshot()
    dyadic = json.loads(dyadic_certificate.read_bytes())["best"]["certificate"]
    ternary = construct(11,complement_word=9783496403349468938453,version=4)
    leaves = {131072:dyadic,177147:ternary}
    if any(m!=leaf["modulus"] or leaf["auxiliary_bits"] for m,leaf in leaves.items()):
        raise ValueError("unexpected experimental modulus or unlabelled state")
    audited = {m:compile_shared_inverse_variant(leaf,coefficient_cap=cap)
               for m,leaf in leaves.items()}

    def loader(m,*,coefficient_cap):
        if m not in audited:
            return compile_shared_inverse_leaf(m,coefficient_cap=coefficient_cap)
        if metrics(audited[m])["maxQ"]>coefficient_cap:
            raise ValueError("experimental leaf is over the requested block cap")
        return audited[m]

    one,two = deterministic_prime_pair(bits,0xc0dec0de)
    target = one*two
    r = JointCatalogCompiler(
        target,one.bit_length(),two.bit_length(),coefficient_cap=cap,unit_loader=loader,
        fold_backend="literal-sum",direct_dyadic=True,project_decoder_relations=True,
        shared_decoder_folds=True,decoder_fold_tail_trits=4,
    )
    live_capacity = math.lcm(*r.inventory)
    if live_capacity>=r.needed:
        raise ValueError("requested width does not require experimental coverage")
    r.inventory.update({131072:2,177147:3})
    original = json.loads(anchor.read_bytes())["joint"]
    menu = []
    replaced = set()
    for raw in original["blocks"]:
        opt = Choice(**dict(raw,moduli=tuple(raw["moduli"])))
        if any(m in (65536,177147) for m in opt.moduli):
            if len(opt.moduli)!=1 or opt.stride or opt.leaf_variants:
                raise ValueError("experimental override requires an unpinned singleton")
            new = 131072 if opt.moduli[0]==65536 else 177147
            replaced.add(new)
            opt = replace(opt,moduli=(new,))
        model,meta = r.build_block(opt.moduli,opt.packet,roots=opt.root_packet,
                                   block_cap=opt.build_cap,leaf_variants=opt.leaf_variants)
        price = _price(model,meta,opt.stride,opt.sign,opt.layout,opt.order)
        menu.append(replace(price,build_cap=opt.build_cap))
    if replaced!=leaves.keys():
        raise ValueError("anchor must include the previous dyadic and experimental ternary powers")
    selection,score = choose_joint_cover(tuple(menu),r.inventory,r.needed)
    result = summarize(r,selection,score,one,two)
    if not leaves.keys()<=set(result["moduli"]) or before!=snapshot():
        raise ValueError("incomplete experimental cover or changed live catalog")
    entries = {
        m:dict(variables=e["variables"],metrics=metrics(e),
               unit_pairs=audited[m]["verification"]["unit_pairs"],fingerprint=inverse_leaf_fingerprint(e))
        for m,e in leaves.items()
    }
    report = dict(bits=bits,target=target,needed=r.needed,coefficient_cap=cap,
                  live_catalog_capacity=live_capacity,protected_catalog_hashes=before,
                  experimental_leaves=entries,anchor=anchor.as_posix(),
                  dyadic_source=dyadic_certificate.as_posix(),sampling_submitted=False,
                  catalog_admitted=False,joint=result)
    atomic_json(output,report)
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--anchor",type=Path,required=True)
    p.add_argument("--dyadic-certificate",type=Path,required=True)
    p.add_argument("--bits",type=int,choices=(97,149),required=True)
    p.add_argument("--cap",type=int,choices=(9,64),required=True)
    a = p.parse_args()
    if a.output.exists() or (a.bits,a.cap) not in ((97,9),(149,64)):
        p.error("fresh receipt and matched 97-bit cap-9 or 149-bit cap-64 replay required")
    r = replay(a.output,a.anchor,a.dyadic_certificate,bits=a.bits,cap=a.cap)
    j = r["joint"]
    print(a.bits,j["logical_variables"],j["logical_couplers"],
          j["maximum_abs_h"],j["maximum_abs_j"],flush=True)


if __name__ == "__main__":
    main()

"""Measure and independently replay jointly priced CRT cover/fold selections."""

import argparse
from dataclasses import asdict
import hashlib
import json
import math
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sat_qubo.shared_crt_joint import (
    JointCatalogCompiler, _compatible_packet, choose_joint_cover, joint_crt_witness,
)
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, SHARED_MAXQ2_CATALOG
from scripts.analyze_dwave_crt_factoring import _logical_metrics, _record
from scripts.analyze_dwave_single_leaf_factoring import _ideal_graph
from scripts.benchmark_dwave_matched_margins import certified_result
from scripts.benchmark_factoring_qubos import deterministic_prime_pair
from scripts.polish_streaming_fixed_leaf import atomic_json


def summarize(runner, selection, score, left, right, *, embed_seconds=0):
    bqm, meta = runner.assemble(selection)
    state = joint_crt_witness(meta, left, right)
    if set(state) != set(bqm.variables) or bqm.energy(state) != 0:
        raise AssertionError("assembled exact factor witness failed")
    lcm = math.lcm(*meta["moduli"])
    if lcm < runner.needed or len(bqm.variables) != score["variables"]:
        raise AssertionError("assembled size or coverage disagrees with exact planner")
    result = dict(score=score, moduli=meta["moduli"], lcm=lcm, zero_energy_witness=True,
                  blocks=[asdict(option) for option in selection], **_logical_metrics(bqm))
    if embed_seconds:
        graph, hardware = _ideal_graph()
        bits = runner.target.bit_length()
        attempts = [_record(bits, left, right, meta["moduli"], bqm, len(bqm.variables), graph,
                            hardware, seed=seed, timeout=embed_seconds, threads=1, tries=2,
                            chainlength_patience=25, max_no_improvement=18)
                    for seed in (77771, 78211)]
        best = min(attempts, key=lambda r: (not r["valid_embedding"],
                                            r["maximum_chain"] or float("inf"),
                                            r["physical_qubits_used"] or float("inf")))
        if best["valid_embedding"] and best["maximum_chain"] <= 11:
            cert = certified_result(bqm.spin, best["embedding"], graph, hardware)
            best["certified_normalized_gap_floor"] = cert["normalized_certified_gap_floor"]
        result.update(best_embedding=best, hardware=asdict(hardware),
                      embedding_trials=[{k: t.get(k) for k in ("seed", "valid_embedding",
                                                    "maximum_chain", "physical_qubits_used")}
                                        for t in attempts])
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--bits", type=int, nargs="+", default=(48, 110))
    p.add_argument("--packet-limit", type=int, choices=range(0, 101), default=24)
    p.add_argument("--mixed-limit", type=int, choices=range(0, 101), default=0)
    p.add_argument("--mixed-layout-probe", type=int, choices=range(0, 21), default=0)
    p.add_argument("--root-limit", type=int, choices=range(0, 41), default=0)
    p.add_argument("--leaf-variant-limit", type=int, choices=range(0, 5), default=0)
    p.add_argument("--packet-variant-limit", type=int, choices=range(0, 9), default=0)
    p.add_argument("--leaf-variant-moduli", type=int, nargs="+",
                   help="optionally focus alternative pricing on this finite modulus list")
    p.add_argument("--max-stride", type=int, default=24)
    p.add_argument("--binding", choices=("hybrid-carry", "carry-save"), default="hybrid-carry")
    p.add_argument("--direct-degree", type=int, choices=range(6, 21), default=12)
    p.add_argument("--direct-dyadic", action="store_true")
    p.add_argument("--project-decoder-relations", action="store_true")
    p.add_argument("--shared-decoder-folds", action="store_true",
                   help="factor common weighted columns of shifted ternary decoders")
    p.add_argument("--decoder-fold-tail-trits",type=int,choices=range(1,13),
                   help="fold only common columns that affect this many high ternary digits")
    p.add_argument("--focus-cover", action="store_true",
                   help="price only prime powers that fit in some full-cover capacity")
    p.add_argument("--coefficient-cap", type=int, choices=range(9, 129), default=64)
    p.add_argument("--fold-backend", choices=("equality", "literal-sum"), default="equality")
    p.add_argument("--seed-packets", type=Path, action="append", default=[],
                   help="matched fixed-cover artifact with known profitable packets")
    p.add_argument("--embed", type=int, nargs="*", default=())
    p.add_argument("--embed-seconds", type=int, choices=range(1, 13), default=7)
    p.add_argument("--seed", type=int, default=0xC0DEC0DE)
    a = p.parse_args()
    if a.output.exists() or any(not 8 <= bits <= 148 for bits in a.bits):
        p.error("fresh artifact and widths in 8..148 required")
    if not set(a.embed) <= set(a.bits) or any(bits > 32 for bits in a.embed):
        p.error("short offline embedding trials are limited to compiled widths <=32")
    if a.decoder_fold_tail_trits is not None and not a.shared_decoder_folds:
        p.error("--decoder-fold-tail-trits requires --shared-decoder-folds")

    def snapshot():
        return {x.name: hashlib.sha256(x.read_bytes()).hexdigest()
                for x in (SHARED_CATALOG, SHARED_MAXQ2_CATALOG)}

    report = dict(format="cryptoqubo.joint-crt-cover.v1", catalog_sha256=snapshot(),
                  records=[], packet_menu_limit=a.packet_limit, max_stride=a.max_stride,
                  mixed_menu_limit=a.mixed_limit, mixed_layout_probe=a.mixed_layout_probe,
                  root_menu_limit=a.root_limit, leaf_variant_limit=a.leaf_variant_limit,
                  packet_variant_limit=a.packet_variant_limit,
                  leaf_variant_moduli=a.leaf_variant_moduli,
                  binding=a.binding, fold_backend=a.fold_backend,
                  coefficient_cap=a.coefficient_cap, seed=a.seed,
                  direct_degree=a.direct_degree, direct_dyadic=a.direct_dyadic,
                  shared_decoder_folds=a.shared_decoder_folds,
                  decoder_fold_tail_trits=a.decoder_fold_tail_trits,
                  focus_cover=a.focus_cover, project_decoder_relations=a.project_decoder_relations,
                  sampling_submitted=False)
    saved = {}
    saved_moduli = {}
    for ref in a.seed_packets:
        anchor = json.loads(ref.read_bytes())
        if "selected" in anchor:
            saved.setdefault(anchor["target"], []).extend(anchor["selected"])
            saved_moduli.setdefault(anchor["target"], set()).update(anchor["moduli"])
        else:
            for r in anchor["records"]:
                saved.setdefault(r["target"], []).extend(
                    (b["stride"], b["sign"], b["moduli"]) for b in r["joint"]["blocks"]
                    if b["stride"] and not b.get("order"))
                saved_moduli.setdefault(r["target"], set()).update(r["joint"]["moduli"])
    for bits in a.bits:
        start = time.perf_counter()
        left, right = deterministic_prime_pair(bits, a.seed)
        runner = JointCatalogCompiler(left*right, left.bit_length(), right.bit_length(),
                                      binding=a.binding, direct_degree=a.direct_degree,
                                      coefficient_cap=a.coefficient_cap,
                                      fold_backend=a.fold_backend, direct_dyadic=a.direct_dyadic,
                                      project_decoder_relations=a.project_decoder_relations,
                                      shared_decoder_folds=a.shared_decoder_folds,
                                      decoder_fold_tail_trits=a.decoder_fold_tail_trits)

        def progress(kind, c):
            if kind in ("packet", "root"):
                print(kind, c.moduli, c.stride, c.sign, c.order, c.layout, c.variables, flush=True)

        seeds = tuple(dict.fromkeys((b, sign, tuple(group))
                                    for b, sign, group in saved.get(runner.target, ())))
        if a.mixed_limit:
            refinements = []
            for i, (b, sign, group) in enumerate(seeds):
                for b2, sign2, group2 in seeds[i+1:]:
                    if b2 == b and sign*sign2 == -1 and not set(group) & set(group2):
                        refinements.append((b, 0, tuple(sorted((*group, *group2)))))
                if b % 2 == 0 and _compatible_packet(b//2, 0, group):
                    refinements.append((b//2, 0, group))
                if sign and len(group) < 4:
                    for m in sorted(saved_moduli.get(runner.target, set()) - set(group)):
                        extra = tuple(sorted((*group, m)))
                        if (all(v in runner.inventory for v in extra)
                                and len({runner.inventory[v] for v in extra}) == len(extra)
                                and _compatible_packet(b, 0, extra)):
                            refinements.append((b, 0, extra))
            seeds = tuple(dict.fromkeys((*seeds, *refinements)))[:12]
        single, packets, census = runner.price(a.max_stride, a.packet_limit, progress=progress,
                                               seeded_packets=seeds, mixed_limit=a.mixed_limit,
                                               mixed_layout_probe=a.mixed_layout_probe,
                                               root_limit=a.root_limit, focus_cover=a.focus_cover,
                                               leaf_variant_limit=a.leaf_variant_limit,
                                               packet_variant_limit=a.packet_variant_limit,
                                               variant_moduli=a.leaf_variant_moduli)
        menu = (*single, *packets)
        vanilla, score0 = choose_joint_cover(single, runner.inventory, runner.needed)
        vanilla_moduli = {m for block in vanilla for m in block.moduli}
        fixed, score1 = choose_joint_cover(tuple(b for b in menu if set(b.moduli) <= vanilla_moduli),
                                           runner.inventory, math.prod(vanilla_moduli))
        joint, score2 = choose_joint_cover(menu, runner.inventory, runner.needed)
        row = dict(bits=bits, target=runner.target, needed=runner.needed,
                   candidate_packets=census["enumerated_packets"], priced_packets=census["tried_packets"],
                   candidate_mixed=census["enumerated_mixed"],
                   candidate_roots=census["enumerated_roots"],
                   retained_packets=len(packets), incumbent_seeds=census["incumbent_seeds"],
                   pruned_inventory=census["pruned_inventory"],
                   singleton_menu=[asdict(c) for c in single],
                   singleton_trials=[p if isinstance(p, dict) else asdict(p)
                                     for p in census["singleton_trials"]],
                   packet_trials=[p if isinstance(p, dict) else asdict(p) for p in census["trials"]],
                   separate=summarize(runner, vanilla, score0, left, right),
                   fixed_cover=summarize(runner, fixed, score1, left, right),
                   joint=summarize(runner, joint, score2, left, right,
                                  embed_seconds=a.embed_seconds if bits in a.embed else 0),
                   seconds=time.perf_counter()-start)
        if a.mixed_limit:
            uniform, uniform_score = choose_joint_cover(tuple(b for b in menu if b.sign),
                                                        runner.inventory, runner.needed)
            row["uniform_sign_joint"] = summarize(runner, uniform, uniform_score, left, right)
        if a.root_limit:
            sign_only, sign_score = choose_joint_cover(tuple(b for b in menu if not b.order),
                                                        runner.inventory, runner.needed)
            row["sign_only_joint"] = summarize(runner, sign_only, sign_score, left, right)
        if snapshot() != report["catalog_sha256"]:
            raise ValueError("catalog changed while benchmarking")
        report["records"].append(row)
        atomic_json(a.output, report)
        print("COVER", bits, row["separate"]["logical_variables"], row["fixed_cover"]["logical_variables"],
              row["joint"]["logical_variables"], row["joint"]["moduli"], flush=True)


if __name__ == "__main__":
    main()

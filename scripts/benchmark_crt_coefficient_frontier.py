"""Compare exact CRT covers under binary coefficient caps; no QPU access."""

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

import networkx as nx
from dwave.embedding import is_valid_embedding
from sat_qubo.shared_crt_joint import (
    Choice, JointCatalogCompiler, _compatible_packet, choose_joint_cover, joint_crt_witness,
)
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, SHARED_MAXQ2_CATALOG
from scripts.analyze_dwave_crt_factoring import _logical_metrics, _record
from scripts.analyze_dwave_single_leaf_factoring import _ideal_graph
from scripts.benchmark_dwave_matched_margins import certified_result
from scripts.benchmark_factoring_qubos import deterministic_prime_pair
from scripts.polish_streaming_fixed_leaf import atomic_json


SEED = 0xC0DEC0DE


def capacity(moduli, inventory):
    """Choose the largest available power of each prime, not their product."""
    largest = {}
    for m in moduli:
        p = inventory[m]
        largest[p] = max(largest.get(p, 1), m)
    return math.prod(largest.values())


def one_flip_ceiling(bqm, witness):
    """An explicit positive-energy state gives a ceiling on the first gap."""
    best = math.inf
    for v in bqm.variables:
        delta = (1 - 2*witness[v]) * (
            bqm.linear[v] + sum(w*witness[u] for u, w in bqm.adj[v].items())
        )
        if delta < 0:
            raise AssertionError("witness is not even a one-flip local minimum")
        if delta > 0:
            best = min(best, delta)
    return None if best == math.inf else best


def offline_embedding(bqm, bits, pair, moduli, seconds, saved, warm_transfer=False):
    graph, hardware = _ideal_graph()
    logical = nx.Graph()
    logical.add_nodes_from(bqm.variables)
    logical.add_edges_from(bqm.quadratic)
    candidates = []
    if saved and set(saved) == set(logical) and is_valid_embedding(saved, logical, graph):
        candidates.append(("verified archived graph", saved, {}))
    trials = []
    for seed in (77771, 78211) if seconds else ():
        row = _record(bits, *pair, moduli, bqm, len(bqm.variables), graph, hardware,
                      seed=seed, timeout=seconds, threads=1, tries=2,
                      chainlength_patience=25, max_no_improvement=18,
                      initial_chains=saved if candidates or warm_transfer else None)
        trials.append({k: row[k] for k in ("seed", "valid_embedding", "maximum_chain",
                                         "physical_qubits_used")})
        if row["valid_embedding"]:
            candidates.append((seed, row["embedding"], {
                k: row[k] for k in ("embedded_maximum_abs_h", "embedded_maximum_abs_j",
                                    "autoscale_divisor", "autoscale_limiting_term")
            }))
    out = []
    for source, emb, nominal in candidates:
        lengths = sorted(map(len, emb.values()))
        row = dict(source=source, maximum_chain=lengths[-1],
                   p95_chain=lengths[math.ceil(.95*len(lengths))-1],
                   physical_qubits=sum(lengths), nominal_embedding=nominal, embedding=emb)
        if lengths[-1] <= 11:
            cert = certified_result(bqm.spin, emb, graph, hardware)
            row.update(normalized_gap_floor=cert["normalized_certified_gap_floor"],
                       autoscale_divisor=cert["autoscale_divisor"],
                       chain_weight_mode=cert["weights"], gauge=cert["gauge"])
        out.append(row)
    return dict(hardware=asdict(hardware), valid_embeddings=out, trials=trials)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--caps", type=int, nargs="+", default=(16, 32, 48, 64, 96, 128))
    parser.add_argument("--bits", type=int, nargs="+", default=(24, 28, 48, 64, 96, 110))
    parser.add_argument("--anchor", type=Path, action="append", default=[])
    parser.add_argument("--archived-28-embedding", type=Path)
    parser.add_argument("--warm-transfer", action="store_true",
                        help="use shared variable names as a heuristic even for a changed graph")
    parser.add_argument("--embed", type=int, nargs="*", default=())
    parser.add_argument("--embed-seconds", type=int, choices=range(0, 13), default=0)
    parser.add_argument("--menu", type=int, choices=range(0, 25), default=8)
    parser.add_argument("--recombine", type=Path,
                        help="reprice the archived winning blocks as one mixed-cap portfolio")
    args = parser.parse_args()
    if (args.output.exists() or not all(9 <= c <= 256 for c in args.caps)
            or not all(8 <= k <= 110 for k in args.bits)
            or not set(args.embed) <= set(args.bits) or any(k > 32 for k in args.embed)):
        parser.error("fresh file, caps 9..256, widths 8..110 and offline embeds <=32 required")

    def snapshot():
        return {f.name: hashlib.sha256(f.read_bytes()).hexdigest()
                for f in (SHARED_CATALOG, SHARED_MAXQ2_CATALOG)}

    if args.recombine:
        recombine(args.recombine, args.output, snapshot)
        return

    seeds = {}
    for path in args.anchor:
        for row in json.loads(path.read_bytes())["records"]:
            seeds.setdefault(row["target"], []).extend(
                (c["stride"], c["sign"], tuple(c["moduli"]))
                for c in row["joint"]["blocks"] if c["stride"] and not c.get("order"))
    archive = (json.loads(args.archived_28_embedding.read_bytes())["best"]["embedding"]
               if args.archived_28_embedding else None)
    report = dict(format="cryptoqubo.crt-coefficient-frontier.v1", seed=SEED,
                  catalog_sha256=snapshot(), records=[], sampling_submitted=False,
                  fold_backend="literal-sum", binding="hybrid-carry", direct_degree=12,
                  packet_menu_per_type=args.menu, anchors=[p.as_posix() for p in args.anchor],
                  requested_caps=args.caps, requested_widths=args.bits,
                  warm_transfer=args.warm_transfer)

    for bits in dict.fromkeys(args.bits):
        pair = deterministic_prime_pair(bits, SEED)
        target = math.prod(pair)
        for cap in dict.fromkeys(args.caps):
            start = time.perf_counter()
            runner = JointCatalogCompiler(target, *(f.bit_length() for f in pair),
                                          coefficient_cap=cap, fold_backend="literal-sum")
            upper = capacity(runner.inventory, runner.inventory)
            row = dict(bits=bits, target=target, cap=cap, factor_bits=runner.widths,
                       required_cover=runner.needed, eligible_moduli=list(runner.inventory),
                       catalog_cover_upper=upper, catalog_cover_floor_bits=upper.bit_length()-1)
            if upper < runner.needed:
                row["status"] = "catalog_capacity_shortfall"
            else:
                supported = list(dict.fromkeys(
                    (stride, sign, group) for stride, sign, group in seeds.get(target, ())
                    if (all(m in runner.inventory for m in group)
                        and _compatible_packet(stride, sign, group))))[:12]
                singles, packets, census = runner.price(
                    max_stride=24, packet_limit=args.menu, mixed_limit=args.menu,
                    mixed_layout_probe=3, seeded_packets=supported)
                row.update(priced_packets=census["tried_packets"], priced_singletons=len(singles),
                           retained_packets=len(packets), anchor_packets=len(supported))
                try:
                    chosen, score = choose_joint_cover((*singles, *packets), runner.inventory,
                                                        runner.needed)
                except ValueError as error:
                    if "cannot cover" not in str(error) and "nonempty finite menu" not in str(error):
                        raise
                    row.update(status="compiled_menu_shortfall", reason=str(error))
                else:
                    bqm, metadata = runner.assemble(chosen)
                    witness = joint_crt_witness(metadata, *pair)
                    if set(witness) != set(bqm.variables) or bqm.energy(witness) != 0:
                        raise AssertionError("incomplete or nonzero exact witness")
                    raw, spin = _logical_metrics(bqm), _logical_metrics(bqm.spin)
                    row.update(status="verified", **raw, total_variables=score["variables"],
                               max_abs_q=max(raw["maximum_abs_h"], raw["maximum_abs_j"]),
                               ising_max_abs_h=spin["maximum_abs_h"],
                               ising_max_abs_j=spin["maximum_abs_j"],
                               one_flip_gap_ceiling=one_flip_ceiling(bqm, witness),
                               zero_energy_witness=True, moduli=metadata["moduli"],
                               cover=math.prod(metadata["moduli"]), blocks=[asdict(c) for c in chosen])
                    if bits in args.embed:
                        row["offline"] = offline_embedding(
                            bqm, bits, pair, metadata["moduli"], args.embed_seconds,
                            archive if bits == 28 else None, args.warm_transfer)
            row["seconds"] = time.perf_counter()-start
            if snapshot() != report["catalog_sha256"]:
                raise ValueError("catalog changed during sweep")
            report["records"].append(row)
            atomic_json(args.output, report)
            print(bits, cap, row["status"], row.get("logical_variables"),
                  row.get("max_abs_q"), row.get("ising_max_abs_h"),
                  row.get("ising_max_abs_j"), upper.bit_length()-1, flush=True)


def recombine(source_path, output, snapshot):
    source = json.loads(source_path.read_bytes())
    if source["catalog_sha256"] != snapshot():
        raise ValueError("catalog changed since the mono-cap price sweep")
    rows = []
    for bits in dict.fromkeys(row["bits"] for row in source["records"]):
        refs = [row for row in source["records"]
                if row["bits"] == bits and row["status"] == "verified"]
        if not refs:
            continue
        pair = deterministic_prime_pair(bits, source["seed"])
        menu = []
        for ref in refs:
            if ref["target"] != math.prod(pair):
                raise ValueError("archived target does not match its seed")
            for block in ref["blocks"]:
                menu.append(Choice(**(block | {"moduli": tuple(block["moduli"]),
                                              "build_cap": ref["cap"]})))
        menu = tuple(dict.fromkeys(menu))
        for ref in refs:
            cap = ref["cap"]
            runner = JointCatalogCompiler(ref["target"], *ref["factor_bits"], coefficient_cap=cap,
                                          fold_backend=source["fold_backend"],
                                          binding=source["binding"],
                                          direct_degree=source["direct_degree"])
            chosen, score = choose_joint_cover(tuple(c for c in menu if c.build_cap <= cap),
                                               runner.inventory, runner.needed)
            if score["variables"] > ref["logical_variables"]:
                raise AssertionError("mixed-cap menu lost its baseline")
            if score["variables"] == ref["logical_variables"]:
                continue
            bqm, meta = runner.assemble(chosen)
            witness = joint_crt_witness(meta, *pair)
            if set(witness) != set(bqm.variables) or bqm.energy(witness) != 0:
                raise AssertionError("mixed-cap witness failed")
            raw, spin = _logical_metrics(bqm), _logical_metrics(bqm.spin)
            row = dict(bits=bits, cap=cap, target=ref["target"], variables_before=ref["logical_variables"],
                       **raw, max_abs_q=max(raw["maximum_abs_h"], raw["maximum_abs_j"]),
                       ising_max_abs_h=spin["maximum_abs_h"], ising_max_abs_j=spin["maximum_abs_j"],
                       one_flip_gap_ceiling=one_flip_ceiling(bqm, witness), zero_energy_witness=True,
                       cover=math.prod(meta["moduli"]), moduli=meta["moduli"],
                       blocks=[asdict(c) for c in chosen])
            rows.append(row)
            print("MIXED CAPS", bits, cap, row["variables_before"], row["logical_variables"],
                  row["max_abs_q"], flush=True)
    if snapshot() != source["catalog_sha256"]:
        raise ValueError("catalog changed during mixed-cap replay")
    atomic_json(output, dict(format="cryptoqubo.crt-coefficient-portfolio.v1",
                             source=source_path.as_posix(), catalog_sha256=source["catalog_sha256"],
                             records=rows, sampling_submitted=False))


if __name__ == "__main__":
    main()

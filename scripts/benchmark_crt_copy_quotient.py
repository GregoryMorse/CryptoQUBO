"""Compare certified copy quotients on matched assembled CRT covers, offline."""

import argparse
from dataclasses import asdict, replace
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import networkx as nx
from dwave.embedding import is_valid_embedding

from sat_qubo.crt_copy_quotient import quotient_crt_copies
from sat_qubo.shared_crt_joint import Choice, JointCatalogCompiler, _price, joint_crt_witness
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, SHARED_MAXQ2_CATALOG
from scripts.analyze_dwave_crt_factoring import _logical_metrics, _record
from scripts.analyze_dwave_single_leaf_factoring import _ideal_graph
from scripts.benchmark_crt_coefficient_frontier import one_flip_ceiling
from scripts.benchmark_dwave_matched_margins import certified_result
from scripts.benchmark_factoring_qubos import deterministic_prime_pair
from scripts.polish_streaming_fixed_leaf import atomic_json


def quotient_embedding(bqm, embedding, aliases, hardware):
    """Merge exact chains or keep connected partial hints for changed graphs."""
    projected = {}
    for v, chain in embedding.items():
        projected.setdefault(aliases.get(v, v), []).extend(chain)
    logical = nx.Graph()
    logical.add_nodes_from(bqm.variables)
    logical.add_edges_from(bqm.quadratic)
    if set(projected) == set(logical) and is_valid_embedding(projected, logical, hardware):
        return projected, "valid-quotient"
    # A dyadic adapter rewrite can change the named primal graph. Such
    # overlap is only a heuristic, never treated as an embedding.
    shared = set(projected) & set(logical)
    if len(shared) * 2 < len(logical):
        return None, "cold"
    return ({v: sorted(max(nx.connected_components(hardware.subgraph(projected[v])),
                            key=len)) for v in shared}, "partial")


def metrics(model, witness):
    raw = _logical_metrics(model)
    spin = _logical_metrics(model.spin)
    return dict(**raw, max_q=max(raw["maximum_abs_j"], raw["maximum_abs_h"]),
                max_h=spin["maximum_abs_h"], max_j=spin["maximum_abs_j"],
                one_flip_gap_ceiling=one_flip_ceiling(model, witness))


def embed_result(bqm, pair, bits, moduli, meta, seconds, old_embedding, seed):
    graph, profile = _ideal_graph()
    alias_seed, mode = (quotient_embedding(bqm, old_embedding, meta["copy_representatives"], graph)
                        if old_embedding else (None, "cold"))
    trial = _record(bits, *pair, moduli, bqm, len(bqm.variables), graph, profile,
                    seed=seed, timeout=seconds, threads=1, tries=2,
                    chainlength_patience=35, max_no_improvement=18, initial_chains=alias_seed)
    result = {k: trial[k] for k in ("seed", "valid_embedding", "physical_qubits_used",
                                   "maximum_chain", "mean_chain", "p95_chain")}
    result.update(quotient_warm_started=bool(alias_seed), warm_mode=mode, hardware=asdict(profile))
    if trial["valid_embedding"]:
        result["embedding"] = trial["embedding"]
        if trial["maximum_chain"] <= 10:
            cert = certified_result(bqm.spin, trial["embedding"], graph, profile)
            result["normalized_gap_floor"] = cert["normalized_certified_gap_floor"]
    return result


def replay(source, row, args):
    bits = row["bits"]
    pair = deterministic_prime_pair(bits, source["seed"])
    target = pair[0]*pair[1]
    old = row["joint"] if "joint" in row else row
    cap = row.get("cap", source.get("coefficient_cap", 64))
    runner = JointCatalogCompiler(target, *(p.bit_length() for p in pair), coefficient_cap=cap,
                                  binding=source["binding"], fold_backend=source["fold_backend"],
                                  direct_degree=source.get("direct_degree", 12),
                                  direct_dyadic=source.get("direct_dyadic", False),
                                  project_decoder_relations=source.get("project_decoder_relations", False))
    choices = tuple(Choice(**(b | {"moduli": tuple(b["moduli"])})) for b in old["blocks"])
    bqm, meta = runner.assemble(choices)
    witness = joint_crt_witness(meta, *pair)
    if (target != row["target"] or bqm.energy(witness) != 0 or set(witness) != set(bqm.variables)
            or len(bqm.variables) != old["logical_variables"]
            or bqm.num_interactions != old["logical_couplers"]):
        raise ValueError("archived logical control did not replay")
    candidates = old.get("offline", {}).get("valid_embeddings", ())
    archived = min((x for x in candidates if x.get("embedding")),
                   key=lambda x: (x["maximum_chain"], x["physical_qubits"]), default={})
    saved = archived.get("embedding") or old.get("best_embedding", {}).get("embedding")
    base = metrics(bqm, witness)
    before_prefix = None
    before_singleton_cap = None
    enabling_prefix = args.direct_dyadic and not runner.direct_dyadic
    if args.singleton_cap and not any(c.moduli == (args.singleton_cap[0],) for c in choices):
        raise ValueError("the requested cap override needs an existing singleton block")
    if enabling_prefix or args.singleton_cap:
        before_prefix = base if enabling_prefix else None
        before_singleton_cap = base if args.singleton_cap else None
        runner.direct_dyadic |= enabling_prefix
        repriced = []
        for old_choice in choices:
            override = args.singleton_cap and old_choice.moduli == (args.singleton_cap[0],)
            if not enabling_prefix and not override:
                repriced.append(old_choice)
                continue
            block_cap = args.singleton_cap[1] if override else old_choice.build_cap
            block, blk = runner.build_block(old_choice.moduli, old_choice.packet,
                                            roots=old_choice.root_packet, block_cap=block_cap,
                                            leaf_variants=old_choice.leaf_variants)
            new = _price(block, blk, old_choice.stride, old_choice.sign,
                         old_choice.layout, old_choice.order)
            repriced.append(replace(new, build_cap=block_cap))
        choices = tuple(repriced)
        bqm, meta = runner.assemble(choices)
        witness = joint_crt_witness(meta, *pair)
        if bqm.energy(witness) != 0 or set(witness) != set(bqm.variables):
            raise ValueError("repriced adapter did not replay")
        base = metrics(bqm, witness)
    used_prefixes = [dict(modulus=leaf["modulus"], prefix=leaf["dyadic_prefix"][:2],
                          residual=leaf["binding_moduli"])
                     for _, part in meta["parts"] for leaf in part["leaves"]
                     if leaf["dyadic_prefix"]]
    # Hold the original spread in both binary and Ising coordinates.
    peak = max(base["max_q"], 1)
    profiles = []
    policies = [(("factor",), "small-first"), (("factor", "internal"), "small-first"),
                (("factor", "internal"), "factor-first")]
    if args.derive_adder_identities:
        policies.extend((("factor", "internal", "derived"), order)
                        for order in ("small-first", "factor-first"))
    if args.carry_parity:
        policies.extend((("factor", "internal", "derived", "parity"), order)
                        for order in ("small-first", "factor-first"))
    for limit in args.degrees:
        for kinds, ordering in policies:
            reduced, info = quotient_crt_copies(bqm, meta, coefficient_cap=peak,
                                                 field_cap=base["max_h"], degree_cap=limit,
                                                 selection=ordering, kinds=kinds)
            state = joint_crt_witness(info, *pair)
            current = metrics(reduced, state)
            if (set(state) != set(reduced.variables) or reduced.energy(state) != 0
                    or current["max_q"] > base["max_q"] or current["max_h"] > base["max_h"]
                    or current["logical_maximum_degree"] > max(limit, base["logical_maximum_degree"])):
                raise AssertionError("quotient exceeded a measured bound or invalidated witness")
            for v, w in info["copy_representatives"].items():
                if witness[v] != state[w]:
                    raise AssertionError("copy quotient altered factor witness")
            result = dict(degree_budget=limit, selection=ordering, kinds=kinds,
                          contractions=info["copy_contractions"], **current)
            profiles.append((result, reduced, info))
    for limit in args.embed_degrees if bits in args.embed else ():
        row2, reduced, info = min((item for item in profiles if item[0]["degree_budget"] == limit),
                                  key=lambda z: (z[0]["logical_variables"], z[0]["max_q"],
                                                 z[0]["logical_couplers"]))
        old_trials = [trial for r in args.warm_rows if r["target"] == target
                      for point in r["alternatives"]
                      if point["degree_budget"] == limit
                      for trial in point.get("embedding_trials", ()) if trial.get("embedding")]

        def embedding_rank(row):
            return (row["maximum_chain"], row["p95_chain"], row["physical_qubits_used"])

        best_seed = min(old_trials, key=embedding_rank, default=None)
        warm = best_seed["embedding"] if best_seed else saved
        row2["embedding_trials"] = []
        for seed in ((170013, 170264, 170515) if best_seed else (231017, 232271)):
            result = embed_result(reduced, pair, bits, meta["moduli"], info, args.seconds, warm, seed)
            row2["embedding_trials"].append(result)
            if (best_seed and result["valid_embedding"] and embedding_rank(result) < embedding_rank(best_seed)):
                best_seed, warm = result, result["embedding"]
    best, _, _ = min(profiles, key=lambda p: (p[0]["logical_variables"], p[0]["max_q"],
                                               p[0]["logical_couplers"]))
    print(bits, cap, base["logical_variables"], best["logical_variables"],
          base["logical_couplers"], best["logical_couplers"], best["contractions"], flush=True)
    return dict(bits=bits, cap=cap, target=target, blocks=[asdict(c) for c in choices],
                moduli=meta["moduli"], baseline=base, before_dyadic_prefix=before_prefix,
                singleton_cap=args.singleton_cap, before_singleton_cap=before_singleton_cap,
                dyadic_prefixes=used_prefixes, alternatives=[r for r, _, _ in profiles], best=best)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--bits", type=int, nargs="+", required=True)
    p.add_argument("--cap", type=int, default=64)
    p.add_argument("--degrees", type=int, nargs="+", default=(8, 10, 12))
    p.add_argument("--embed", type=int, nargs="*", default=())
    p.add_argument("--embed-degrees", type=int, nargs="+", default=(8, 10))
    p.add_argument("--seconds", type=int, choices=range(1, 16), default=8)
    p.add_argument("--direct-dyadic", action="store_true")
    p.add_argument("--derive-adder-identities", action="store_true",
                   help="also compare exact parity and integer carry identities")
    p.add_argument("--carry-parity", action="store_true",
                   help="also use global GF(2) consequences of exact carry blocks")
    p.add_argument("--singleton-cap", nargs=2, type=int, metavar=("MODULUS", "CAP"),
                   help="reprice one singleton block at a lower build cap before compaction")
    p.add_argument("--warm-profile", type=Path,
                   help="refine an earlier quotient embedding rather than its uncontracted seed")
    args = p.parse_args()
    if (args.output.exists() or not all(6 <= d <= 16 for d in args.degrees)
            or any(b > 40 for b in args.embed)
            or (args.singleton_cap and not 9 <= args.singleton_cap[1] <= args.cap)
            or (args.embed and not set(args.embed_degrees) <= set(args.degrees))):
        p.error("fresh artifact, maximum included merge degree 16, and offline widths <=40 required")
    raw = args.reference.read_bytes()
    source = json.loads(raw)
    args.warm_rows = json.loads(args.warm_profile.read_bytes())["records"] if args.warm_profile else ()

    def catalog_snapshot():
        return {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                for p in (SHARED_CATALOG, SHARED_MAXQ2_CATALOG)}

    report = dict(source=args.reference.as_posix(), source_sha256=hashlib.sha256(raw).hexdigest(),
                  warm_profile=args.warm_profile.as_posix() if args.warm_profile else None,
                  catalog_sha256=catalog_snapshot(), records=[], sampling_submitted=False)
    for row in source["records"]:
        if (row["bits"] not in args.bits or row.get("status", "verified") != "verified"
                or row.get("cap", source.get("coefficient_cap", 64)) != args.cap):
            continue
        report["records"].append(replay(source, row, args))
        if catalog_snapshot() != report["catalog_sha256"]:
            raise ValueError("catalog changed during the replay")
        atomic_json(args.output, report)
    if {r["bits"] for r in report["records"]} != set(args.bits):
        raise ValueError("missing requested verified source row")


if __name__ == "__main__":
    main()

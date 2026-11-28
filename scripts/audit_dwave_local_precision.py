"""Compare bounded coefficient-error sensitivity on saved matched embeddings."""

from argparse import ArgumentParser
from dataclasses import asdict
from functools import partial
import hashlib
from itertools import combinations
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from dwave.embedding import embed_bqm, is_valid_embedding
import networkx as nx

from sat_qubo.block_multiplication_qubo import (
    coefficient_two_ported_serial_factoring_bqm, coefficient_two_serial_witness,
)
from sat_qubo.shared_crt_joint import Choice, JointCatalogCompiler, joint_crt_witness
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, SHARED_MAXQ2_CATALOG, compile_shared_binary_controller_leaf,
    compile_shared_inverse_variant, shared_leaf_rank,
)
from scripts.analyze_dwave_single_leaf_factoring import _ideal_graph, embedded_ising_scale
from scripts.benchmark_factoring_qubos import deterministic_prime_pair
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.replay_dwave_crt_witness_margins import singleton_deltas


def local_audit(logical, physical, embedding, sample, divisor, *, factor_product=None, factors=None):
    """Worst-case independent errors on nonzero programmed h and J only."""
    owner = {q: v for v, chain in embedding.items() for q in chain}
    phys_sample = {q: sample[v] for q, v in owner.items()}
    active = {q: int(h != 0) for q, h in physical.linear.items()}
    edges = {q: {r for r, j in adj.items() if j} for q, adj in physical.adj.items()}
    nh = {v: sum(active[q] for q in chain) for v, chain in embedding.items()}
    nj = dict.fromkeys(embedding, 0)
    between = {}
    for (q, r), j in physical.quadratic.items():
        u, v = owner[q], owner[r]
        if j and u != v:
            nj[u] += 1
            nj[v] += 1
            key = frozenset((u, v))
            between[key] = between.get(key, 0) + 1
    singles = singleton_deltas(logical, sample)
    physical_singles = singleton_deltas(physical, phys_sample)

    def record(delta, h, j, move):
        if delta < -1e-8:
            raise ValueError("negative tested move at the verified witness")
        groups = [row]
        if factor_product is not None and "invalid_factor_readout" in row:
            pair = factor_product(move)
            if pair[0] * pair[1] != factors[0] * factors[1]:
                if abs(delta) < 1e-8:
                    raise ValueError("invalid decoded product at zero energy")
                groups.append(row["invalid_factor_readout"])
        for group in groups:
            group["checked"] += 1
        if abs(delta) < 1e-8:
            row["ties"] += 1
            return
        if h + j == 0:
            raise ValueError("positive energy move must change some programmed terms")
        radius = delta / (2 * (h + j) * divisor)
        for group in groups:
            if group["worst"] is None or radius < group["worst"]["tie_radius"]:
                group["worst"] = dict(tie_radius=radius, normalized_delta=delta/divisor,
                                      field_terms=h, coupler_terms=j, move=list(move))
                if group is not row:
                    group["worst"]["decoded_factors"] = list(pair)

    report = {}
    for mode in ("one_logical_flip", "two_logical_flips", "proper_chain_cut"):
        row = report[mode] = dict(checked=0, ties=0, worst=None)
        if factor_product is not None and mode != "proper_chain_cut":
            row["invalid_factor_readout"] = dict(checked=0, worst=None)
        if mode == "one_logical_flip":
            for v, d in singles.items():
                record(d, nh[v], nj[v], (v,))
        elif mode == "two_logical_flips":
            for u, v in combinations(singles, 2):
                d = singles[u] + singles[v] + 4 * logical.get_quadratic(u, v, default=0) * sample[u] * sample[v]
                j = nj[u] + nj[v] - 2 * between.get(frozenset((u, v)), 0)
                record(d, nh[u] + nh[v], j, (u, v))
        else:
            for chain in embedding.values():
                if len(chain) > 11:
                    raise ValueError("bounded cut enumeration needs chains of length at most 11")
                for size in range(1, len(chain)):
                    for move in combinations(chain, size):
                        subset = set(move)
                        h = sum(active[q] for q in move)
                        j = sum(len(edges[q] - subset) for q in move)
                        d = sum(physical_singles[q] for q in move) + 4 * sum(
                            physical.get_quadratic(q, r, default=0) * phys_sample[q] * phys_sample[r]
                            for q, r in combinations(move, 2)
                        )
                        record(d, h, j, move)
    return report


def read(path):
    return json.loads(Path(path).read_bytes())


def readout_decoder(pair, witness, ports, *, complemented=False):
    """Decode intact-chain flips relative to a validated binary factor readout."""
    masks = {}
    for side, word in enumerate(ports):
        value = (1 << (len(word) - 1)) | 1  # Known MSB and odd parity.
        for bit, port in enumerate(word[1:-1], 1):
            if port in masks or port not in witness:
                raise ValueError("factor readout must have distinct physical ports")
            masks[port] = (side, 1 << bit)
            value |= (witness[port] ^ complemented) << bit
        if value != pair[side]:
            raise ValueError("factor readout does not reproduce its witness")

    def flipped(move):
        values = list(pair)
        for port in move:
            if port in masks:
                side, mask = masks[port]
                values[side] ^= mask
        return values

    return flipped


def rebuild(path, factors=None, *, shared_catalog=SHARED_CATALOG):
    saved = read(path)
    if "reference" in saved:
        source = read(saved["reference"])
        hashes = {name: hashlib.sha256(p.read_bytes()).hexdigest() for name, p in (
            (SHARED_CATALOG.name, shared_catalog), (SHARED_MAXQ2_CATALOG.name, SHARED_MAXQ2_CATALOG),
        )}
        if hashes != source["catalog_sha256"]:
            raise ValueError("catalog snapshot mismatch")
        bits, cap = saved["bits"], source["coefficient_cap"]
        a, b = deterministic_prime_pair(bits, source["seed"])
        row = next(r for r in source["records"] if r["bits"] == bits)
        points = [entry for file in (shared_catalog, SHARED_MAXQ2_CATALOG)
                  for payload in (read(file),)
                  for entry in (*payload["entries"], *payload.get("coefficient_frontier_variants", ()))]

        def load(modulus, *, coefficient_cap):
            candidates = (x for x in points if x["modulus"] == modulus
                          and max(map(abs, x["coefficients"]), default=0) <= coefficient_cap)
            return compile_shared_inverse_variant(min(candidates, key=shared_leaf_rank),
                                                  coefficient_cap=coefficient_cap)

        blocks = row["joint"]["blocks"]
        if any(b.get("leaf_variants") for b in blocks):
            raise ValueError("audit-only snapshot replay needs native leaves")
        compiler = JointCatalogCompiler(
            a*b, a.bit_length(), b.bit_length(), binding=source["binding"],
            fold_backend=source["fold_backend"], direct_degree=source["direct_degree"],
            direct_dyadic=source["direct_dyadic"], coefficient_cap=cap,
            project_decoder_relations=source["project_decoder_relations"],
            unit_loader=load,
        )
        compiler.controller_loader = partial(compile_shared_binary_controller_leaf, path=shared_catalog)
        bqm, meta = compiler.assemble(tuple(Choice(**(x | {"moduli": tuple(x["moduli"])}))
                                            for x in blocks))
        witness = joint_crt_witness(meta, a, b)
        ports = [[None, *(meta["factor_ports"][v] for v in meta["parts"][0][1]["words"][side]), None]
                 for side in ("left", "right")]
        decoder = readout_decoder((a, b), witness, ports)
        metrics = saved["best"]
        name = f"shared CRT cap {cap}"
    else:
        a, b = factors
        bqm, meta = coefficient_two_ported_serial_factoring_bqm(a*b, a.bit_length(), b.bit_length())
        witness = coefficient_two_serial_witness(meta, a, b)
        decoder = readout_decoder((a, b), witness, [meta["left_physical"], meta["right_physical"]],
                                  complemented=True)
        metrics = saved
        name = "coefficient-two schoolbook"
    if (a*b != metrics["target"] or set(witness) != set(bqm.variables) or bqm.energy(witness) != 0
            or len(bqm.variables) != metrics["logical_variables"]
            or bqm.num_interactions != metrics["logical_couplers"]):
        raise ValueError("saved QUBO and its factor witness did not replay")
    return name, (a, b), bqm, witness, metrics["embedding"], saved["chain_certificate"], decoder


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("crt", nargs="+", type=Path, help="matched joint CRT embedding audits")
    p.add_argument("--control", required=True, type=Path, help="matched coefficient-two audit")
    p.add_argument("--shared-catalog", type=Path, default=SHARED_CATALOG,
                   help="snapshot with the SHA256 recorded by the matched CRT preflight")
    p.add_argument("--output", required=True, type=Path)
    args = p.parse_args()
    if args.output.exists():
        p.error("fresh output required")
    graph, profile = _ideal_graph()
    rows, factors = [], None
    for path in (*args.crt, args.control):
        name, pair, bqm, witness, emb, cert, decoder = rebuild(path, factors, shared_catalog=args.shared_catalog)
        if factors is not None and factors != pair:
            raise ValueError("expected the same target and factor witness in all rows")
        factors = pair
        logical = bqm.spin
        source = nx.Graph()
        source.add_nodes_from(logical.variables)
        source.add_edges_from(logical.quadratic)
        if set(emb) != set(source) or not is_valid_embedding(emb, source, graph):
            raise ValueError("saved embedding does not match the rebuilt graph")
        sample = {v: 2*witness[v]-1 for v in logical.variables}
        for v in cert["flips"]:
            logical.flip_variable(v)
            sample[v] *= -1
        uniform = cert["weights"] == "certified_uniform"
        physical = embed_bqm(logical, emb, graph,
                             chain_strength=cert["maximum_strength"] if uniform else 1.0)
        if not uniform:
            for u, v, strength in cert["edge_strengths"]:
                physical.set_quadratic(u, v, -strength)
                physical.offset += strength - 1.0
        divisor = embedded_ising_scale(physical, graph, profile)["autoscale_divisor"]
        if abs(divisor - cert["autoscale_divisor"]) > 1e-10:
            raise ValueError("programming divisor mismatch")
        audit = local_audit(logical, physical, emb, sample, divisor, factor_product=decoder, factors=pair)
        rows.append(dict(name=name, source=path.as_posix(), max_abs_ising_h=max(map(abs, physical.linear.values())),
                         physical_qubits=len(physical.variables), autoscale_divisor=divisor, **audit))
        print(name, {k: v["worst"]["tie_radius"] if v["worst"] else None for k, v in audit.items()}, flush=True)
        print("invalid factors", {k: v["invalid_factor_readout"]["worst"] for k, v in audit.items()
                                  if "invalid_factor_readout" in v}, flush=True)
    atomic_json(args.output, dict(schema="cryptoqubo.dwave_local_precision.v2", target=factors[0]*factors[1],
                                  hardware=asdict(profile), sampling_submitted=False, models=rows,
                                  scope="Equally bounded independent additive errors on nonzero physical h and J; positive-energy moves from one witness. Invalid-factor minima use intact chains and one designated readout copy of each factor bit, without postprocessing."))


if __name__ == "__main__":
    main()

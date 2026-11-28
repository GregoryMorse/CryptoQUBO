"""Replay an exact joint-CRT QUBO and warm-start bounded offline chain refinement."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from dwave.embedding import is_valid_embedding
import networkx as nx

from sat_qubo.shared_crt_joint import Choice, JointCatalogCompiler, joint_crt_witness
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, SHARED_MAXQ2_CATALOG
from scripts.analyze_dwave_crt_factoring import _record
from scripts.analyze_dwave_single_leaf_factoring import _ideal_graph
from scripts.benchmark_dwave_matched_margins import certified_result
from scripts.benchmark_factoring_qubos import deterministic_prime_pair
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.replay_dwave_crt_witness_margins import logical_neighborhood


def rank(record):
    return (not record["valid_embedding"], record["maximum_chain"] or float("inf"),
            record["p95_chain"] or float("inf"), record["physical_qubits_used"] or float("inf"))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--bits", type=int, required=True)
    p.add_argument("--seconds", type=int, choices=range(1, 16), default=8)
    p.add_argument("--retries", type=int, choices=range(4), default=2,
                   help="use 0 to audit a saved valid embedding without searching")
    p.add_argument("--warm-reference", type=Path,
                   help="optional embedding of the same target, including from another coefficient cap")
    a = p.parse_args()
    if a.output.exists() or not 8 <= a.bits <= 32:
        p.error("fresh artifact and a small offline target required")
    source = json.loads(a.reference.read_bytes())
    hashes = {x.name: hashlib.sha256(x.read_bytes()).hexdigest()
              for x in (SHARED_CATALOG, SHARED_MAXQ2_CATALOG)}
    if hashes != source["catalog_sha256"]:
        raise ValueError("current catalog differs from the embedding's verified source")
    row = next(r for r in source["records"] if r["bits"] == a.bits)
    result = row["joint"]
    left, right = deterministic_prime_pair(a.bits, source["seed"])
    runner = JointCatalogCompiler(left*right, left.bit_length(), right.bit_length(),
                                  binding=source["binding"], fold_backend=source["fold_backend"],
                                  direct_degree=source.get("direct_degree", 12),
                                  direct_dyadic=source.get("direct_dyadic", False),
                                  coefficient_cap=source.get("coefficient_cap", 64),
                                  project_decoder_relations=source.get("project_decoder_relations", False))
    choices = tuple(Choice(**(b | {"moduli": tuple(b["moduli"])})) for b in result["blocks"])
    bqm, meta = runner.assemble(choices)
    witness = joint_crt_witness(meta, left, right)
    if (row["target"] != left*right or set(witness) != set(bqm.variables) or bqm.energy(witness) != 0
            or len(bqm.variables) != result["logical_variables"]
            or bqm.num_interactions != result["logical_couplers"]):
        raise ValueError("saved logical QUBO did not replay")
    graph, hardware = _ideal_graph()
    logical = nx.Graph()
    logical.add_nodes_from(bqm.variables)
    logical.add_edges_from(bqm.quadratic)
    best = result["best_embedding"]
    if best["valid_embedding"] and (set(best["embedding"]) != set(logical)
            or not is_valid_embedding(best["embedding"], logical, graph)):
        raise ValueError("saved embedding does not match rebuilt graph")
    warm_chains = best["embedding"] or {}
    if a.warm_reference:
        warm = json.loads(a.warm_reference.read_bytes())
        if "best" in warm:
            anchor = warm["best"]
        else:
            anchor = next(r["joint"]["best_embedding"]
                          for r in warm["records"] if r["bits"] == a.bits)
        if not anchor["valid_embedding"] or anchor["target"] != left*right:
            raise ValueError("warm reference needs a valid embedding for the same target")
        warm_chains = {v: chain for v, chain in anchor["embedding"].items() if v in logical}
        if not a.retries:
            origin = Path(warm["reference"]) if "best" in warm else a.warm_reference
            if (origin.resolve() != a.reference.resolve()
                    or set(anchor["embedding"]) != set(logical)
                    or not is_valid_embedding(warm_chains, logical, graph)
                    or anchor["logical_variables"] != len(logical)
                    or anchor["logical_couplers"] != logical.number_of_edges()):
                raise ValueError("audit-only warm reference must be from the same saved model")
            best = anchor
    if not warm_chains:
        raise ValueError("no saved chains overlap the rebuilt graph")
    comparisons = [best]
    for i in range(a.retries):
        point = _record(a.bits, left, right, meta["moduli"], bqm, len(bqm.variables), graph, hardware,
                        seed=170013 + i*251, timeout=a.seconds, threads=1, tries=1,
                        chainlength_patience=50, max_no_improvement=25,
                        initial_chains=warm_chains)
        comparisons.append(point)
        if rank(point) < rank(best):
            best = point
            warm_chains = best["embedding"]
        print("WARM", a.bits, i, point["physical_qubits_used"], point["maximum_chain"], flush=True)
    out = dict(reference=a.reference.as_posix(), bits=a.bits, logical_variables=len(bqm.variables),
               old_physical=result["best_embedding"]["physical_qubits_used"],
               old_chain=result["best_embedding"]["maximum_chain"], best=best,
               warm_reference=a.warm_reference.as_posix() if a.warm_reference else None,
               trials=[{k: t[k] for k in ("seed", "valid_embedding", "maximum_chain", "physical_qubits_used")}
                       for t in comparisons], sampling_submitted=False)
    if best["valid_embedding"] and best["maximum_chain"] <= 11:
        if not all(float(c).is_integer() for c in (
                bqm.offset, *bqm.linear.values(), *bqm.quadratic.values())):
            raise ValueError("unit energy gap floor requires integer binary energies")
        spin = bqm.spin
        cert = certified_result(spin, best["embedding"], graph, hardware)
        nearby = logical_neighborhood(spin, {u: 2*x-1 for u, x in witness.items()})
        if nearby["flip_counts"]["negative"]:
            raise ValueError("a logical neighbor is below the zero-energy witness")
        out["certified_normalized_gap_floor"] = cert["normalized_certified_gap_floor"]
        out["logical_neighborhood"] = nearby
        out["maximum_logical_abs_ising_h"] = max(map(abs, spin.linear.values()), default=0)
        out["maximum_logical_abs_ising_j"] = max(map(abs, spin.quadratic.values()), default=0)
        out["chain_certificate"] = cert
        if nearby["minimum_positive_energy"] == 1:
            # A chain-consistent excitation attains the floor if repairing any
            # broken chain gains at least one unit in the ideal embedded model.
            out["nominal_normalized_classical_gap"] = cert["normalized_certified_gap_floor"]
    atomic_json(a.output, out)


if __name__ == "__main__":
    main()

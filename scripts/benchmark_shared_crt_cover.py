"""Price complete shared CRT blocks and validate the selected bounded covers."""

import argparse
from dataclasses import asdict
import hashlib
import json
import math
from pathlib import Path
import sys

from dwave.embedding import is_valid_embedding
import networkx as nx

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sat_qubo.shared_crt import (
    carry_save_shared_crt_factoring_bqm, carry_save_shared_crt_witness, plan_shared_crt_cover,
)
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, SHARED_MAXQ2_CATALOG
from scripts.analyze_dwave_crt_factoring import _logical_metrics, _record
from scripts.analyze_dwave_single_leaf_factoring import _ideal_graph
from scripts.benchmark_dwave_matched_margins import certified_result
from scripts.benchmark_factoring_qubos import deterministic_prime_pair
from scripts.polish_streaming_fixed_leaf import atomic_json


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bits", nargs="+", type=int, required=True)
    p.add_argument("--exclude", nargs="*", type=int, default=())
    p.add_argument("--timeout", type=int, choices=range(0, 16), default=0)
    p.add_argument("--embedding-reference", type=Path)
    p.add_argument("--embedding-trials", type=int, choices=range(1, 4), default=1)
    p.add_argument("--binding", choices=("carry-save", "signed-carry", "balanced-carry", "hybrid-carry"),
                   default="carry-save")
    p.add_argument("--direct-degree", type=int, choices=range(6, 21), default=12)
    p.add_argument("--fixed-covers", type=Path,
                   help="reuse requested widths and moduli, without re-optimizing the cover")
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    if a.output.exists() or any(not 8 <= n <= 110 for n in a.bits):
        p.error("fresh file and widths 8 through 110 required")
    graph, profile = _ideal_graph()
    catalogs = (SHARED_CATALOG, SHARED_MAXQ2_CATALOG)
    snapshot = {path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in catalogs}
    ref = {}
    fixed = {}
    if a.fixed_covers:
        source = json.loads(a.fixed_covers.read_bytes())
        fixed = {row["bits"]: row for row in source["records"] if row.get("status") == "built"}
    if a.embedding_reference:
        source = json.loads(a.embedding_reference.read_bytes())
        ref = {row["bits"]: row for row in source["records"]
               if row.get("embedding", {}).get("valid_embedding")}
    result = dict(format="cryptoqubo.shared-crt-cover-sweep.v1", records=[], sampling_submitted=False,
                  hardware=asdict(profile), exclude=a.exclude, catalog_sha256=snapshot,
                  binding=a.binding, direct_degree=a.direct_degree,
                  fixed_covers=str(a.fixed_covers) if a.fixed_covers else None)
    for bits in a.bits:
        factors = deterministic_prime_pair(bits, 0xC0DEC0DE)
        widths = tuple(v.bit_length() for v in factors)
        target = math.prod(factors)
        row = dict(bits=bits, target=target)
        reference = ref.get(bits)
        if reference and reference["target"] != target:
            raise ValueError("warm start must use the same target")
        if a.fixed_covers and (bits not in fixed or fixed[bits]["target"] != target or reference):
            raise ValueError("fixed cover must match the target and cannot be combined with a warm embedding")
        try:
            if reference:
                moduli, plan = tuple(reference["moduli"]), reference["plan"]
            elif a.fixed_covers:
                moduli, plan = tuple(fixed[bits]["moduli"]), {}
            else:
                moduli, plan = plan_shared_crt_cover(target, *widths, exclude_moduli=a.exclude,
                                                     binding=a.binding, direct_degree=a.direct_degree)
        except ValueError as error:
            if "does not cover" not in str(error):
                raise
            row.update(status="no_current_catalog_cover")
        else:
            bqm, meta = carry_save_shared_crt_factoring_bqm(
                target, *widths, moduli, binding=a.binding, direct_degree=a.direct_degree)
            witness = carry_save_shared_crt_witness(meta, *factors)
            if set(witness) != set(bqm.variables) or bqm.energy(witness) != 0:
                raise AssertionError("selected shared cover factor witness failed")
            row.update(status="built", moduli=moduli, lcm=math.lcm(*moduli), plan=plan,
                       **_logical_metrics(bqm))
            if a.timeout:
                seed = 177013 + bits
                trials = [reference["embedding"]] if reference else []
                warm = reference["embedding"]["embedding"] if reference else None
                if warm:
                    source_graph = nx.Graph()
                    source_graph.add_nodes_from(bqm.variables)
                    source_graph.add_edges_from(bqm.quadratic)
                    if set(warm) != set(source_graph) or not is_valid_embedding(warm, source_graph, graph):
                        raise ValueError("saved embedding does not fit the rebuilt logical graph")
                for step in range(a.embedding_trials):
                    trial = _record(bits, *factors, moduli, bqm, len(bqm.variables), graph,
                                    profile, seed=seed + step * 191, timeout=a.timeout, threads=1,
                                    tries=2, chainlength_patience=30, max_no_improvement=16,
                                    initial_chains=warm)
                    trials.append(trial)
                embedding = min(trials, key=lambda r: (
                    not r["valid_embedding"], r["maximum_chain"] or float("inf"),
                    r["p95_chain"] or float("inf"), r["physical_qubits_used"] or float("inf"),
                ))
                if embedding["valid_embedding"] and embedding["maximum_chain"] <= 11:
                    cert = certified_result(bqm.spin, embedding["embedding"], graph, profile)
                    embedding["certified_normalized_gap_floor"] = cert["normalized_certified_gap_floor"]
                row["embedding"] = embedding
                row["trial_summary"] = [{k: t.get(k) for k in ("seed", "valid_embedding",
                                          "maximum_chain", "p95_chain", "physical_qubits_used")}
                                        for t in trials]
        if any(hashlib.sha256(path.read_bytes()).hexdigest() != snapshot[path.name] for path in catalogs):
            raise ValueError("catalog changed during measured model compilation")
        result["records"].append(row)
        atomic_json(a.output, result)
        print(bits, row["status"], row.get("moduli"), row.get("logical_variables"),
              row.get("logical_couplers"), row.get("plan", {}).get("standalone_variable_price"),
              row.get("embedding", {}).get("physical_qubits_used"),
              row.get("embedding", {}).get("maximum_chain"), flush=True)


if __name__ == "__main__":
    main()

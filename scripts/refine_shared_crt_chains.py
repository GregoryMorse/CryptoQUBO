"""Shorten only offending branch sets by bounded connected-cover MILPs."""

import argparse
import json
from pathlib import Path
import sys
import warnings

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from dwave.embedding import is_valid_embedding
import networkx as nx
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

from sat_qubo.shared_crt import carry_save_shared_crt_factoring_bqm, carry_save_shared_crt_witness
from scripts.analyze_dwave_single_leaf_factoring import _ideal_graph, _percentile
from scripts.benchmark_dwave_matched_margins import certified_result
from scripts.polish_streaming_fixed_leaf import atomic_json


def connected_cover(graph, pool, required, limit, seconds):
    """Minimum connected hitting set inside a finite hardware neighborhood."""
    pool = sorted(pool)
    indices = {v: i for i, v in enumerate(pool)}
    n = len(pool)
    arcs = [(indices[u], indices[v]) for u in pool for v in graph[u] if v in indices]
    incoming, outgoing = [[] for _ in pool], [[] for _ in pool]
    for k, (u, v) in enumerate(arcs, 3*n):
        outgoing[u].append(k)
        incoming[v].append(k)
    count = 3*n + len(arcs)
    rows, cols, values, lower, upper = [], [], [], [], []

    def add(terms, lo, hi):
        for col, val in terms.items():
            rows.append(len(lower))
            cols.append(col)
            values.append(val)
        lower.append(lo)
        upper.append(hi)

    add(dict.fromkeys(range(n), 1), 1, limit)
    add(dict.fromkeys(range(n, 2*n), 1), 1, 1)
    for reach in required:
        options = reach.intersection(indices)
        if not options:
            return None, "empty_hit_set"
        add({indices[u]: 1 for u in options}, 1, np.inf)
    for u in range(n):
        add({u: -1, n+u: 1}, -np.inf, 0)
        add({2*n+u: 1, n+u: -limit}, -np.inf, 0)
        add({**dict.fromkeys(incoming[u], 1), u: -limit}, -np.inf, 0)
        add({**dict.fromkeys(outgoing[u], 1), u: -limit}, -np.inf, 0)
        add({**dict.fromkeys(incoming[u], 1), **dict.fromkeys(outgoing[u], -1),
             2*n+u: 1, u: -1}, 0, 0)
    matrix = coo_matrix((values, (rows, cols)), shape=(len(lower), count)).tocsc()
    objective = np.r_[np.ones(n), np.zeros(count-n)]
    bounds = Bounds(np.zeros(count), np.r_[np.ones(2*n), np.full(count-2*n, limit)])
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Unrecognized options detected.*")
        result = milp(objective, integrality=np.r_[np.ones(2*n), np.zeros(count-2*n)],
                      bounds=bounds, constraints=LinearConstraint(matrix, lower, upper),
                      options={"time_limit": seconds, "threads": 1})
    if result.x is None:
        return None, f"no_candidate_status_{result.status}"
    selected = {u for i, u in enumerate(pool) if result.x[i] > .5}
    if (not selected or len(selected) > limit or not nx.is_connected(graph.subgraph(selected))
            or not all(selected & reach for reach in required)):
        raise ValueError("numeric relocation failed exact graph replay")
    return sorted(selected), f"replayed_candidate_status_{result.status}"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--target", type=int, choices=(5, 6, 7), default=7)
    a = p.parse_args()
    source = json.loads(a.source.read_bytes())
    if a.output.exists() or len(source["records"]) != 1:
        p.error("single source row and fresh output required")
    record = source["records"][0]
    ref = record["embedding"]
    bqm, data = carry_save_shared_crt_factoring_bqm(ref["target"], *ref["factor_bits"], ref["moduli"],
                                                   binding=source.get("binding", "carry-save"),
                                                   direct_degree=source.get("direct_degree", 12))
    witness = carry_save_shared_crt_witness(data, ref["left_factor"], ref["right_factor"])
    if set(witness) != set(bqm.variables) or bqm.energy(witness) != 0:
        raise ValueError("rebuilt factor witness failed")
    graph, profile = _ideal_graph()
    logical = nx.Graph()
    logical.add_nodes_from(bqm.variables)
    logical.add_edges_from(bqm.quadratic)
    embedding = ref["embedding"]
    if set(embedding) != set(logical) or not is_valid_embedding(embedding, logical, graph):
        raise ValueError("initial embedding is invalid on the rebuilt graph")
    occupied = {u for chain in embedding.values() for u in chain}
    attempts = []
    for variable in sorted(v for v, chain in embedding.items() if len(chain) > a.target):
        old = set(embedding[variable])
        accessible = set(graph) - (occupied - old)
        required = [{u for v in embedding[neighbor] for u in graph[v]} & accessible
                    for neighbor in logical[variable]]
        pool = set(old)
        for radius in (1, 2):
            pool.update({v for u in pool for v in graph[u]} & accessible)
            if len(pool) > 420:
                break
            result, status = connected_cover(graph, pool, required, a.target, 1.8)
            attempts.append(dict(variable=variable, radius=radius, pool=len(pool), status=status,
                                 new_chain_length=len(result) if result else None))
            if result:
                embedding[variable] = result
                occupied = (occupied - old) | set(result)
                break
    if not is_valid_embedding(embedding, logical, graph):
        raise ValueError("relocation invalidated the final embedding")
    lengths = list(map(len, embedding.values()))
    result = dict(bits=record["bits"], target=record["target"], moduli=ref["moduli"],
                  attempts=attempts, maximum_chain=max(lengths), physical_qubits=len(occupied),
                  p95_chain=_percentile(lengths, .95), embedding=embedding, sampling_submitted=False)
    if max(lengths) <= 11:
        cert = certified_result(bqm.spin, embedding, graph, profile)
        result["certified_normalized_gap_floor"] = cert["normalized_certified_gap_floor"]
    atomic_json(a.output, result)
    print(len(attempts), result["physical_qubits"], result["maximum_chain"],
          result["p95_chain"], result.get("certified_normalized_gap_floor"), flush=True)


if __name__ == "__main__":
    main()

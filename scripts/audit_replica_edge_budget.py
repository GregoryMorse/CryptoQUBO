"""Exact width witnesses against coefficient-faithful clone-only cap repair."""

import argparse
from pathlib import Path
import sys

import networkx as nx

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, _zero_auxiliary_terms, load_modular_cache
from scripts.compress_catalog_affine_ports import digest
from scripts.polish_streaming_fixed_leaf import atomic_json


def certified_copy_bound(n, couplers, cap):
    """A disjoint-edge certificate even if all cross-copy pairs are allowed."""
    if cap < 1:
        raise ValueError("positive integer cap required")
    graph = nx.Graph()
    for edge, q in couplers.items():
        demand = (abs(q)+cap-1)//cap
        if demand > 1:
            extra = min(a+(demand+a-1)//a-2 for a in range(1, demand+1))
            graph.add_edge(*edge, extra=extra, coefficient=q, required_pair_products=demand)
    witness = sorted(tuple(sorted(e)) for e in nx.max_weight_matching(graph, weight="extra"))
    if len({i for e in witness for i in e}) != 2*len(witness):
        raise AssertionError("certificate edges are not disjoint")
    rows = [dict(edge=list(e), **graph.edges[e]) for e in witness]
    return dict(variables=n, required_width_at_least=n+sum(e["extra"] for e in rows),
                heavy_couplers=len(graph.edges), witness=rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--moduli", type=int, nargs="+", default=(67, 71, 73, 79))
    p.add_argument("--cap", type=int, default=64)
    args = p.parse_args()
    if args.output.exists() or not 1 <= args.cap <= 1024:
        p.error("fresh output and finite coefficient cap required")
    stamp = digest(DEFAULT_MODULAR_CACHE)
    cache = load_modular_cache()
    rows = []
    for m in args.moduli:
        e = cache[m, 1, False]
        if e[7]:
            raise ValueError("zero-auxiliary legacy penalty required")
        n = len(e[2])+len(e[3])
        row = certified_copy_bound(n, _zero_auxiliary_terms(e[6], n)[2], args.cap)
        rows.append(dict(modulus=m, **row))
        print(m, row["required_width_at_least"], flush=True)
    if digest(DEFAULT_MODULAR_CACHE) != stamp:
        raise ValueError("legacy source changed")
    atomic_json(args.output, dict(legacy_sha256=stamp, cap=args.cap, records=rows,
        scope="Only models that recover the same original quadratic on the consistent-copy subspace, up to gauge/additive constant, and use no unrelated coordinates."))


if __name__ == "__main__":
    main()

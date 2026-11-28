"""Reallocate signed Ising terms on a fixed embedding and replay chain certificates.

Offline only. LP solutions propose allocations; dyadic replay certifies the
logical restriction and all chain cuts before the result is used.
"""

from argparse import ArgumentParser
from collections import defaultdict
from dataclasses import asdict
from fractions import Fraction
from itertools import combinations
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import dimod
from dwave.embedding import embed_bqm, is_valid_embedding
from dwave.system.coupling_groups import coupling_groups
import networkx as nx
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

from scripts.analyze_dwave_single_leaf_factoring import _ideal_graph, embedded_ising_scale
from scripts.audit_dwave_local_precision import local_audit, rebuild
from scripts.optimize_dwave_chain_preflight import (
    cut_obligations, edge, minimum_repair_bound, with_chain_weights,
)
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.replay_dwave_crt_witness_margins import logical_neighborhood


def allocation_groups(logical, embedding, physical_graph):
    """Return nonzero logical totals and every available matching placement."""
    owner = {q: v for v, chain in embedding.items() for q in chain}
    links = defaultdict(list)
    for q, r in physical_graph.edges:
        if owner[q] != owner[r]:
            links[edge(owner[q], owner[r])].append(edge(q, r))
    fields = [(float(h), tuple(embedding[v])) for v, h in logical.linear.items() if h]
    bonds = [(float(j), tuple(links[edge(u, v)]))
             for (u, v), j in logical.quadratic.items() if j]
    if any(not choices for _, choices in bonds):
        raise ValueError("missing physical coupler for a logical term")
    return fields, bonds, owner


def round_partition(values, total, grid=4096):
    """Nonnegative dyadic split with the exact original total, not a tolerance."""
    numerator = Fraction(abs(total)) * grid
    if numerator.denominator != 1 or len(values) == 0:
        raise ValueError("unrepresentable original bias or empty partition")
    mass = sum(max(0, x) for x in values)
    if not mass:
        return [total, *([0.0] * (len(values) - 1))]
    targets = [max(0, x) * int(numerator) / mass for x in values]
    counts = [math.floor(v) for v in targets]
    order = sorted(range(len(counts)), key=lambda i: targets[i] - counts[i], reverse=True)
    for i in order[:int(numerator) - sum(counts)]:
        counts[i] += 1
    if sum(counts) != numerator:
        raise ValueError("could not preserve the logical bias exactly")
    return [math.copysign(c / grid, total) for c in counts]


def _mix(left, right):
    """Best fixed convex mixing policy for one baseline cut."""
    keys = tuple(left.keys() | right.keys())
    a = [left.get(k, 0) for k in keys]
    b = [right.get(k, 0) for k in keys]
    points = [0.0, 1.0, *(y / (x+y) for x, y in zip(a, b) if x*y > 0)]
    return min(points, key=lambda w: sum(abs((1-w)*y-w*x) for x, y in zip(a, b)))


def redistribute(logical, embedding, graph, profile, baseline, *, repair_margin=1):
    """Use one fixed mixing policy per cut, then certify the exact output."""
    if not isinstance(repair_margin, int) or repair_margin < 1:
        raise ValueError("repair margin must be a positive integer")
    half_margin = Fraction(repair_margin, 2)
    pg = graph.subgraph(baseline.variables)
    field_groups, bond_groups, owner = allocation_groups(logical, embedding, pg)
    internal, _, _ = cut_obligations(baseline, embedding)
    field, bond, partitions = {}, {}, []
    objective = [0.0] * len(internal) + [1.0]
    divisor = len(internal)
    ir, ic, data, rhs, je, ke, eq_data, eq_rhs = [], [], [], [], [], [], [], []

    def upper(terms, limit):
        for k, x in terms.items():
            if x:
                ir.append(len(rhs)); ic.append(k); data.append(x)
        rhs.append(limit)

    def partition(terms, total):
        for k in terms:
            je.append(len(eq_rhs)); ke.append(k); eq_data.append(1.0)
        eq_rhs.append(abs(total))

    def new_variable():
        i = len(objective)
        objective.append(0.0)
        return i

    for groups, lookup, limits in ((field_groups, field, profile.h_range),
                                   (bond_groups, bond, profile.extended_j_range or profile.j_range)):
        for total, choices in groups:
            sign = 1 if total > 0 else -1
            ids = []
            for q in choices:
                i = new_variable()
                ids.append(i)
                lookup[q] = (i, sign)
                upper({i: 1, divisor: -abs(limits[sign > 0])}, 0)
            partition(ids, total)
            partitions.append((lookup, total, choices, ids))

    low, _ = profile.extended_j_range or profile.j_range
    for i in internal.values():
        upper({i: 1, divisor: low}, 0)
    if profile.per_group_coupling_range is not None:
        groups = coupling_groups(pg)
        limits = profile.per_group_coupling_range
    elif profile.per_qubit_coupling_range is not None:
        groups = (list(pg.edges(q)) for q in pg)
        limits = profile.per_qubit_coupling_range
    else:
        groups = ()
        limits = (0, 0)
    for group in groups:
        terms = {}
        for u, v in group:
            p = edge(u, v)
            if p in internal:
                terms[internal[p]] = -1
            elif p in bond:
                i, sign = bond[p]
                terms[i] = sign
        if terms:
            upper({**terms, divisor: -limits[1]}, 0)
            upper({**{i: -w for i, w in terms.items()}, divisor: limits[0]}, 0)

    incidents = defaultdict(list)
    for p, (i, sign) in bond.items():
        u, v = tuple(p)
        old = baseline.get_quadratic(u, v, default=0)
        incidents[u].append((v, i, sign, old))
        incidents[v].append((u, i, sign, old))
    for logical_v, (anchor, *rest) in embedding.items():
        for n in range(len(rest)):
            for subset in combinations(rest, n):
                left = {anchor, *subset}
                a, b = defaultdict(float), defaultdict(float)
                vectors = defaultdict(dict)
                crossing = {}
                for q in (anchor, *rest):
                    side = a if q in left else b
                    if q in field:
                        i, sign = field[q]
                        vectors[None][i] = (q, sign)
                        side[None] += baseline.linear[q]
                    for r, i, sign, old in incidents[q]:
                        assert owner[r] != logical_v
                        vectors[r][i] = (q, sign)
                        side[r] += old
                    if q in left:
                        for r in pg[q]:
                            p = edge(q, r)
                            if r not in left and p in internal:
                                crossing[internal[p]] = -1
                mix = _mix(a, b)
                costs = dict(crossing)
                for kids in vectors.values():
                    coeffs = {i: (-mix if q in left else 1-mix)*sgn
                              for i, (q, sgn) in kids.items()}
                    if not any(coeffs.values()):
                        continue
                    t = new_variable()
                    costs[t] = 1
                    upper({**coeffs, t: -1}, 0)
                    upper({**{i: -v for i, v in coeffs.items()}, t: -1}, 0)
                upper(costs, -float(half_margin))

    shape = len(objective)
    result = linprog(objective,
        A_ub=coo_matrix((data, (ir, ic)), shape=(len(rhs), shape)).tocsc(), b_ub=rhs,
        A_eq=coo_matrix((eq_data, (je, ke)), shape=(len(eq_rhs), shape)).tocsc(), b_eq=eq_rhs,
        bounds=(0, None), method="highs", options={"time_limit": 45})
    if not result.success:
        raise RuntimeError(f"allocation LP: {result.message}")

    unit = dimod.BinaryQuadraticModel(dict.fromkeys(pg, 0), {}, logical.offset, dimod.SPIN)
    for lookup, total, choices, ids in partitions:
        for q, bias in zip(choices, round_partition([result.x[i] for i in ids], total)):
            if not bias:
                continue
            if lookup is field:
                unit.linear[q] = bias
            else:
                unit.set_quadratic(*tuple(q), bias)
    for pair in internal:
        unit.set_quadratic(*tuple(pair), -1)
        unit.offset += 1
    chains, _, cuts = cut_obligations(unit, embedding)
    # Repair any shortfall from rounding with a uniform increment to the LP
    # strengths. The exact checker also reoptimizes the mix for each cut.
    weights = [0.0] * len(internal)
    for p, i in chains.items():
        weights[i] = math.ceil(max(0.0, result.x[internal[p]]) * 4096) / 4096
    slack = max((max(Fraction(0), (cost + half_margin - sum(
        Fraction(weights[i]) for i in cut)) / len(cut)) for cut, cost in cuts), default=0)
    weights = [w + math.ceil(slack * 4096) / 4096 for w in weights]
    bound = minimum_repair_bound(cuts, weights)
    if bound is not None and bound < repair_margin:
        raise ValueError("exact chain replay failed")
    physical = with_chain_weights(unit, chains, weights)
    verify_aligned(logical, physical, embedding, graph)
    return physical, dict(lp_divisor=float(result.fun), checked_cuts=len(cuts),
                          repair_margin=None if bound is None else str(bound))


def verify_aligned(logical, physical, embedding, graph):
    """Compare exact field, coupling and offset sums on the aligned subspace."""
    owner = {q: v for v, chain in embedding.items() for q in chain}
    h, j = defaultdict(Fraction), defaultdict(Fraction)
    offset = Fraction(physical.offset)
    for q, v in physical.linear.items():
        h[owner[q]] += Fraction(v)
    for (q, r), v in physical.quadratic.items():
        if not graph.has_edge(q, r):
            raise ValueError("programmed a nonhardware edge")
        if owner[q] == owner[r]:
            offset += Fraction(v)
        else:
            j[edge(owner[q], owner[r])] += Fraction(v)
    if (dict(h) != {v: Fraction(w) for v, w in logical.linear.items()}
            or {p: w for p, w in j.items() if w} != {
                edge(u, v): Fraction(w) for (u, v), w in logical.quadratic.items() if w}
            or offset != Fraction(logical.offset)):
        raise ValueError("programming altered the aligned logical objective")


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("inputs", nargs="+", type=Path)
    p.add_argument("--shared-catalog", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--repair-margins", nargs="+", type=int, choices=range(1, 17), default=[1])
    args = p.parse_args()
    if args.output.exists():
        p.error("fresh output required")
    graph, profile = _ideal_graph()
    report = dict(hardware=asdict(profile), sampling_submitted=False, models=[])
    for path in args.inputs:
        name, pair, bqm, witness, emb, cert, decode = rebuild(path, shared_catalog=args.shared_catalog)
        logical = bqm.spin
        source = nx.Graph()
        source.add_nodes_from(logical.variables)
        source.add_edges_from(logical.quadratic)
        if set(emb) != set(source) or not is_valid_embedding(emb, source, graph):
            raise ValueError("not a matching embedding")
        if max(map(len, emb.values())) > 8:
            raise ValueError("bounded run restricted to chain length at most eight")
        sample = {v: 2*witness[v] - 1 for v in logical.variables}
        for v in cert["flips"]:
            logical.flip_variable(v)
            sample[v] *= -1
        if not all(float(c).is_integer() for c in (*bqm.linear.values(), *bqm.quadratic.values())):
            raise ValueError("the unit gap floor requires integral binary biases")
        local_excitation = logical_neighborhood(logical, sample)["minimum_positive_energy"]
        baseline = embed_bqm(logical, emb, graph, chain_strength=1.0)
        for reserve in dict.fromkeys(args.repair_margins):
            # Optimization needs no factor information; only the offline audit below does.
            ans, proof = redistribute(logical, emb, graph, profile, baseline, repair_margin=reserve)
            metrics = embedded_ising_scale(ans, graph, profile)
            audit = local_audit(logical, ans, emb, sample, metrics["autoscale_divisor"],
                                factor_product=decode, factors=pair)
            gap_floor = 1/metrics["autoscale_divisor"]
            row = dict(model=name, target=pair[0]*pair[1], source=path.as_posix(),
                       requested_repair_margin=reserve, logical_variables=len(logical.variables),
                       physical_qubits=len(ans.variables), maximum_chain=max(map(len, emb.values())),
                       baseline_divisor=cert["autoscale_divisor"], normalized_gap_floor=gap_floor,
                       minimum_positive_logical_energy_in_two_flip_neighborhood=local_excitation,
                       **proof, **metrics, audit=audit,
                       fields=[[q, v] for q, v in ans.linear.items() if v],
                       couplers=[[q, r, v] for (q, r), v in ans.quadratic.items() if v],
                       offset=ans.offset, gauge=cert["flips"])
            report["models"].append(row)
            atomic_json(args.output, report)
            print(name, "reserve", reserve, "divisor", row["baseline_divisor"], "->",
                  row["autoscale_divisor"], flush=True)


if __name__ == "__main__":
    main()

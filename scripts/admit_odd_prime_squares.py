"""Publish solver-free prime square charts after independent complete cube audits."""

import argparse
from collections import Counter
import hashlib
from itertools import product
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from compiler.odd_prime_square import construct
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, compile_shared_inverse_leaf, inverse_leaf_fingerprint, metrics,
    shared_leaf_rank, verify_shared_leaf_certificate,
)
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_round244_1024 import shared_summary


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def factorized_cube_audit(coefficients, width, max_cut=18):
    """Exact full-cube audit when a short vertex cover leaves independent bits."""
    offset, h, graph = _zero_auxiliary_terms(coefficients, width)
    edges = [(i,j,v) for (i,j),v in graph.items() if v]
    pending, cut = edges[:], []
    while pending:
        degree = Counter(i for a,b,_ in pending for i in (a,b))
        pivot = min(degree, key=lambda i: (-degree[i],i))
        cut.append(pivot)
        pending = [row for row in pending if pivot not in row[:2]]
        if len(cut) > max_cut:
            raise ValueError("factorized cube audit needs a smaller vertex cover")
    free = tuple(sorted(set(range(width)) - set(cut)))
    cut = set(cut)
    inside, across = [], {j: [] for j in free}
    for i,j,v in edges:
        if i in cut and j in cut:
            inside.append((i,j,v))
        elif i in cut:
            across[j].append((i,v))
        elif j in cut:
            across[i].append((j,v))
        else:
            raise AssertionError("audit cut does not cover every interaction")
    cut = tuple(sorted(cut))
    zeros, invalid_min = [], None
    for row in product((0,1), repeat=len(cut)):
        b = dict(zip(cut,row))
        residual = [h[j]+sum(v*b[i] for i,v in across[j]) for j in free]
        minimum = (offset + sum(h[i]*b[i] for i in cut)
                   + sum(v*b[i]*b[j] for i,j,v in inside)
                   + sum(min(0,v) for v in residual))
        if minimum < 0:
            raise ValueError("negative energy on the cube")
        if minimum == 0:
            fixed = sum(b[i] << i for i in cut)
            fixed += sum(1 << j for j,v in zip(free,residual) if v < 0)
            tied = [j for j,v in zip(free,residual) if v == 0]
            if len(tied) > 14:
                raise ValueError("zero graph exceeds audit memory guard")
            zeros.extend(fixed + sum(x << j for x,j in zip(vec,tied))
                         for vec in product((0,1), repeat=len(tied)))
            values = [abs(v) for v in residual if v]
            minimum = min(values) if values else None
        if minimum is not None:
            invalid_min = minimum if invalid_min is None else min(invalid_min,minimum)
    if not zeros or invalid_min is None or invalid_min < 1:
        raise ValueError("unexpected degenerate factorized cube")
    return dict(status="verified", assignments=1 << width, integer_arithmetic=True,
                minimum_energy=0, minimum_invalid_energy=invalid_min,
                vertex_cover=cut, conditional_branches=1 << len(cut),
                all_zero_words=sorted(zeros))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--primes", nargs="+", type=int, choices=(5,7,11,13,17,19,23), default=(11,13,17))
    p.add_argument("--commit", action="store_true")
    p.add_argument("--replace-existing", action="store_true")
    p.add_argument("--parent-charts", action="store_true",
                   help="stage generic parent lifts; retain over-budget candidates outside the catalog")
    args = p.parse_args()
    if args.output.exists():
        p.error("use a fresh receipt")
    directory = args.output.parent
    before = SHARED_CATALOG.read_bytes()
    bank = json.loads(before)
    existing = {x["modulus"]:x for x in bank["entries"]}
    records, outside = [], []
    if len(args.primes) != len(set(args.primes)):
        p.error("primes must be distinct")
    for prime in args.primes:
        if args.parent_charts:
            from compiler.prime_square_parent_lift import construct as lift
            point = lift(compile_shared_inverse_leaf(prime))
            source = "compiler/prime_square_parent_lift.py"
        else:
            point = construct(prime)
            source = "compiler/odd_prime_square.py"
        m, n = point["modulus"], point["variables"]
        score = metrics(point)
        prior = existing.get(m)
        size_limit = 4*(m-1).bit_length()
        eligible = (not point["auxiliary_bits"] and n<=size_limit and score["maxQ"]<=16
                    and (prior is None or args.replace_existing
                         and shared_leaf_rank(point)<shared_leaf_rank(prior)))
        if not eligible and not args.parent_charts:
            raise ValueError("only compact bounded new rows or strict improvements are eligible")
        point["verification"] = proof = verify_shared_leaf_certificate(point)
        if n <= 27:
            oracle = GrayHalfCubeOracle(dict(point, width=n))
            failed, scan = oracle.scan(point["coefficients"], exact=True, deadline=time.monotonic()+60)
        else:
            failed, scan = False, factorized_cube_audit(point["coefficients"], n)
        if (failed or scan["status"] != "verified" or scan["assignments"] != 1 << n
                or scan["all_zero_words"] != proof["all_zero_words"]):
            raise ValueError("independent complete integer scan disagreed")
        point.update(metrics=score, source=source,
                     proof_scope="typed zero graph plus independent entire integer cube",
                     independent_full_cube_audit=scan)
        if eligible:
            if prior is not None:
                bank["entries"].remove(prior)
            bank["entries"].append(point)
        else:
            outside.append(point)
        records.append(dict(modulus=m, variables=n, metrics=score,
                            eligible=eligible, size_limit=size_limit, prior_metrics=metrics(prior) if prior else None,
                            unit_pairs=proof["unit_pairs"], fingerprint=inverse_leaf_fingerprint(point),
                            independent_full_cube_audit=scan))
        print(m, n, score, proof["unit_pairs"], scan["assignments"], flush=True)
    bank["entries"].sort(key=lambda e: e["modulus"])
    rendered = shared_summary(bank)
    if any(r["eligible"] for r in records):
        atomic_json(directory/"staged_square_catalog.json", bank)
        atomic_text(directory/"staged_square_catalog.txt", rendered)
    if outside:
        atomic_json(directory/"verified_outside_catalog.json",outside)
    out = dict(status="staged", published=False, before_sha256=sha(before), records=records)
    if args.commit:
        if not all(r["eligible"] for r in records):
            raise ValueError("cannot publish a batch with over-budget or non-improving candidates")
        if SHARED_CATALOG.read_bytes() != before:
            raise ValueError("live catalog changed during proof")
        atomic_text(directory/"before_squares_catalog.json", before.decode("utf-8"))
        atomic_text(directory/"before_squares_catalog.txt", SHARED_CATALOG.with_suffix(".txt").read_text("utf-8"))
        atomic_json(SHARED_CATALOG, bank)
        atomic_text(SHARED_CATALOG.with_suffix(".txt"), rendered)
        out.update(status="published", published=True, after_sha256=sha(SHARED_CATALOG.read_bytes()))
    atomic_json(args.output, out)


if __name__ == "__main__":
    main()

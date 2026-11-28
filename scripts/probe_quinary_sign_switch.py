"""Enumerate small signed top-digit charts and independently audit separators."""

import argparse
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
import math
from pathlib import Path
import sys
import time

import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.polish_streaming_fixed_leaf import atomic_json


def axes(width):
    vectors = sorted({min((a, b), (-a % 5, -b % 5)) for a, b in product(range(5), repeat=2)}
                     - {(0, 0)})
    for weights in combinations_with_replacement(vectors, width):
        codes = [tuple(sum(pair[k] for j, pair in enumerate(weights) if word >> j & 1) % 5
                       for k in range(2)) for word in range(1 << width)]
        a_values, b_values = [set() for _ in range(5)], [set() for _ in range(5)]
        for a, b in codes:
            a_values[b].add(a)
            b_values[a].add(b)
        for a0, b0 in product(range(5), repeat=2):
            if len(a_values[b0]) == len(b_values[a0]) == 5:
                yield weights, codes, a0, b0


def truth(codes, a0, b0):
    labels, groups = [], [[] for _ in range(10)]
    for word, (a, b) in enumerate(codes):
        a, b = (a-a0) % 5, (b-b0) % 5
        x, y = (a+b) % 5, (a-b) % 5
        for h in (0, 1):
            index = 2*word+h
            good = y == (1-2*h)*x % 5
            labels.append((h, x, y, good))
            if good:
                groups[5*h+x].append(index)
    return labels, groups


def integer_candidate(q, features, labels):
    fractions = [Fraction(float(w)).limit_denominator(4096) for w in q]
    scale = math.lcm(*(v.denominator for v in fractions))
    integer = [int(scale*v) for v in fractions]
    energies = [sum(w*int(v) for w, v in zip(integer, row)) for row in features]
    if any(e < int(not row[3]) for row, e in zip(labels, energies)):
        return None
    zeros = [(row[0], row[1]) for row, e in zip(labels, energies) if e == 0]
    if set(zeros) != set(product(range(2), range(5))):
        return None
    return integer


def census(width, seconds, limit):
    stop = time.monotonic()+seconds
    n = width+1
    bits = [tuple(word >> i & 1 for i in range(n)) for word in range(1 << n)]
    matrix = np.array([(*b, *(b[i]*b[j] for i, j in combinations(range(n), 2)), 1)
                       for b in bits], dtype=np.int64)
    stats = dict(new_bits=width, status="exhausted", arithmetic_charts=0,
                 unique_zero_patterns=0, forced_row_rejections=0,
                 attempted_sections=0, verified=[])
    seen = set()
    for weights, decoded, a0, b0 in axes(width):
        if time.monotonic() >= stop:
            stats["status"] = "bounded_timeout"
            break
        labels, groups = truth(decoded, a0, b0)
        lower = -np.array([int(not t[3]) for t in labels])
        stats["arithmetic_charts"] += 1
        key = tuple(sorted(map(tuple, groups)))
        if key in seen:
            continue
        seen.add(key)
        stats["unique_zero_patterns"] += 1

        def visit(zeros, checked):
            if time.monotonic() >= stop:
                stats["status"] = "bounded_timeout"
                return None
            stats["attempted_sections"] += 1
            result = linprog(np.zeros(matrix.shape[1]), A_ub=-matrix, b_ub=lower,
                             A_eq=matrix[list(zeros)], b_eq=np.zeros(len(zeros)),
                             bounds=(None, None), method="highs",
                             options={"time_limit": max(.05, stop-time.monotonic())})
            if not result.success:
                if result.status == 2 and not checked:
                    stats["forced_row_rejections"] += 1
                return None
            q = integer_candidate(result.x, matrix, labels)
            if q is not None:
                return q
            choices = [i for i in range(len(groups)) if i not in checked and len(groups[i]) > 1]
            if not choices:
                return None
            energy = matrix @ result.x
            k = min(choices, key=lambda i: (min(energy[groups[i]]) <= 1e-7, len(groups[i]), i))
            for word in sorted(groups[k], key=lambda w: energy[w]):
                if found := visit((*zeros, word), checked | {k}):
                    return found
            return None

        if q := visit(tuple(g[0] for g in groups if len(g) == 1), set()):
            point = dict(weights=weights, offsets=(a0, b0), coefficients=q,
                         max_q=max(map(abs, q)), nnz=sum(bool(u) for u in q))
            stats["verified"].append(point)
            print("SIGN_SWITCH", width, point, flush=True)
        if len(stats["verified"]) >= limit:
            stats["status"] = "solution_budget"
            break
    return stats


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--bits", type=int, choices=(3, 4, 5), nargs="+", default=(4, 5))
    p.add_argument("--seconds", type=int, choices=range(1, 61), default=20)
    p.add_argument("--limit", type=int, choices=range(1, 25), default=4)
    args = p.parse_args()
    if args.output.exists():
        p.error("fresh artifact required")
    output = []
    for width in args.bits:
        output.append(census(width, args.seconds, args.limit))
        atomic_json(args.output, dict(scope="all axis-column multisets modulo 5; integer audited positives",
                                     records=output))
        print({k: v for k, v in output[-1].items() if k != "verified"}, flush=True)


if __name__ == "__main__":
    main()

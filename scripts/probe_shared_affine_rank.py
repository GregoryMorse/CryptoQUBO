"""Exact diagnostic for affine state elimination on complete zero charts.

A nonzero modular minor certifies full rational column rank, not a general
quadratization lower bound. Deficient charts get exact rational relations;
metadata alone is never used as an elimination certificate.
"""
from __future__ import annotations
import argparse
import math
from pathlib import Path
import sys
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json, features
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, verify_shared_leaf


def affine_chart_rank(bits):
    """Return an exact finite-chart rank certificate and any affine relations."""
    bits = np.asarray(bits)
    if bits.ndim != 2 or not len(bits) or bits.shape[1] > 20 or not np.all((bits == 0) | (bits == 1)):
        raise ValueError('nonempty bounded Boolean chart required')
    chart = np.column_stack((np.ones(len(bits), dtype=np.int64), bits)).astype(np.int64)
    prime = 65521
    reduced = chart.copy()
    row_ids = np.arange(len(chart))
    rank = 0
    pivots = []
    for column in range(chart.shape[1]):
        choices = np.flatnonzero(reduced[rank:, column] % prime)
        if not len(choices):
            continue
        at = rank + int(choices[0])
        reduced[[rank, at]] = reduced[[at, rank]]
        row_ids[[rank, at]] = row_ids[[at, rank]]
        pivots.append(int(row_ids[rank]))
        reduced[rank] = reduced[rank] * pow(int(reduced[rank, column]), -1, prime) % prime
        reduced[rank+1:] = (reduced[rank+1:] - reduced[rank+1:, column, None] * reduced[rank]) % prime
        rank += 1
        if rank == chart.shape[1]:
            break
    report = dict(chart_words=len(chart), columns=chart.shape[1], modular_prime=prime,
                  modular_rank=rank, independent_row_indices=pivots,
                  full_rational_rank_certified=rank == chart.shape[1], exact_affine_relations=[],
                  not_a_general_quadratization_lower_bound=True)
    if rank < chart.shape[1]:
        import sympy as sp
        # A modular basis need not span the rational row space. Grow a small
        # rational basis using whole-chart counterexamples to its nullspace.
        # Never build a large symbolic matrix or infer deficiency from one prime.
        basis = [chart[i].tolist() for i in pivots]
        while True:
            exact = sp.Matrix(basis)
            nullspace = exact.nullspace()
            missing = None
            for vector in nullspace:
                denominator = math.lcm(*(int(v.q) for v in vector))
                relation = [int(v * denominator) for v in vector]
                divisor = math.gcd(*relation)
                relation = [v // divisor for v in relation]
                if sum(map(abs, relation)) >= 2**40:
                    raise ValueError('relation exceeds exact int64 audit envelope')
                violations = np.flatnonzero(chart @ np.asarray(relation, dtype=np.int64))
                if len(violations):
                    missing = int(violations[0])
                    break
            if missing is None:
                break
            basis.append(chart[missing].tolist())
        report['rational_rank'] = exact.rank()
        for vector in nullspace:
            denominator = math.lcm(*(int(v.q) for v in vector))
            relation = [int(v * denominator) for v in vector]
            divisor = math.gcd(*relation)
            relation = [v // divisor for v in relation]
            if next(v for v in relation if v) < 0:
                relation = [-v for v in relation]
            if sum(map(abs, relation)) >= 2**40:
                raise ValueError('relation exceeds exact int64 audit envelope')
            if np.any(chart @ np.asarray(relation, dtype=np.int64)):
                raise AssertionError('proposed affine relation failed whole-chart audit')
            report['exact_affine_relations'].append(relation)
    return report


def probe(moduli, output):
    reports = []
    for modulus in moduli:
        leaf = compile_shared_inverse_leaf(modulus)
        verify_shared_leaf(leaf)
        n = leaf['variables']
        if n > 16:
            raise ValueError('small complete-chart diagnostic only')
        words = np.arange(1 << n, dtype=np.uint64)
        bits, matrix = features(words, n)
        energies = matrix.astype(np.int64) @ np.asarray(leaf['coefficients'], dtype=np.int64)
        zeros = np.flatnonzero(energies == 0)
        rank = affine_chart_rank(bits[zeros])
        rank['modulus'] = modulus
        rank['physical_variables'] = n
        rank['independent_raw_zero_words'] = [int(words[zeros[i]]) for i in rank['independent_row_indices']]
        rank['source_maxQ'] = max(map(abs, leaf['coefficients']))
        reports.append(rank)
        print({k: rank[k] for k in ('modulus', 'physical_variables', 'chart_words', 'modular_rank', 'full_rational_rank_certified')}, flush=True)
    report = dict(format='cryptoqubo.complete-chart-affine-rank.v1', results=reports,
                  public_catalog_mutated=False, uniform_linear_recurrence_proved=False)
    atomic_json(output, report)
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--moduli', type=int, nargs='+', default=[512, 1024])
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    probe(args.moduli, args.output)

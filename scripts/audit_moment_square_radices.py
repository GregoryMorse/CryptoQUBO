"""Independently replay tight affine square-output radix reconstruction.

The producer uses cumulant recursion. This checker instead takes a
truncated formal logarithm of the moment generating series, uses the
coefficient identity for the product of (1-root*t), and trial-divides the
resulting polynomial. It independently enumerates all reflection-invariant
image multisets. These are decoder-cover decisions, never QUBO decisions.
"""
from pathlib import Path
from itertools import combinations_with_replacement
from math import comb, factorial
import argparse
import hashlib
import json
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def series_product(a, b, order, p):
    result = [0] * (order + 1)
    for i, x in enumerate(a):
        if x:
            for j in range(min(len(b), order + 1 - i)):
                result[i + j] = (result[i + j] + x * b[j]) % p
    return result


def log_series_moments(moments, p):
    """Coefficients of log(E exp(t*X)), not cumulant recurrence."""
    order = len(moments) - 1
    if order >= p or moments[0] != 1:
        raise ValueError('unsupported moment generating series')
    u = [x * pow(factorial(i), -1, p) % p
         for i, x in enumerate(moments)]
    u[0] = 0
    power = [1] + [0] * order
    result = [0] * (order + 1)
    for r in range(1, order + 1):
        power = series_product(power, u, order, p)
        scale = pow(r, -1, p) * (1 if r % 2 else -1)
        result = [(x + scale * y) % p for x, y in zip(result, power)]
    return result


def reconstruct(counts, p, k, center):
    half = center * pow(2, -1, p) % p
    den = pow(sum(counts), -1, p)
    moments = [sum(c * pow((x - half) % p, j, p)
                   for x, c in enumerate(counts)) * den % p
               for j in range(2 * k + 1)]
    target = log_series_moments(moments, p)
    rad = log_series_moments([int(j % 2 == 0)
                             for j in range(2 * k + 1)], p)
    if any(rad[j] == 0 for j in range(2, 2 * k + 1, 2)):
        raise ValueError('zero Rademacher log coefficient: audit incomplete')
    powers = [0] + [target[2 * j] * pow(rad[2 * j], -1, p) % p
                    for j in range(1, k + 1)]
    # P(t)=prod_i(1-root_i*t); P'/P=-sum_j powers[j]*t^(j-1).
    polynomial = [1]
    for d in range(1, k + 1):
        polynomial.append(-sum(powers[j] * polynomial[d - j]
                               for j in range(1, d + 1)) * pow(d, -1, p) % p)
    if not polynomial[-1]:
        return None
    roots = []
    remaining = polynomial[:]
    for root in sorted({i * i % p for i in range(1, p)}):
        # remaining has ascending coefficients in t. Divide by (1-root*t).
        while len(remaining) > 1:
            quotient = [remaining[0]]
            for value in remaining[1:-1]:
                quotient.append((value + root * quotient[-1]) % p)
            if (remaining[-1] + root * quotient[-1]) % p:
                break
            roots.append(root)
            remaining = quotient
    if len(roots) != k:
        return None
    weights = sorted(min(2 * x % p, -2 * x % p)
                     for root in roots
                     for x in [next(x for x in range(1, p) if x * x % p == root)])
    offset = (center - sum(weights)) * pow(2, -1, p) % p
    values = [offset]
    for weight in weights:
        values.extend([(x + weight) % p for x in values])
    actual = [0] * p
    for value in values:
        actual[value] += 1
    return (tuple(weights), offset) if actual == counts else None


def audit_record(record):
    p, k = record['modulus'], record['width']
    if not record['complete_up_to_square_scaling_literal_gauges_and_permutations']:
        raise ValueError('producer did not complete: no exhaustive audit claim')
    if 2 * k >= p or len({x * x % p for x in range(p)}) <= 2 ** (k - 1):
        raise ValueError('audit requires tight width; zero digits must be impossible')
    residues = {x * x % p for x in range(p)}
    nonsquare = next(x for x in range(1, p) if x not in residues)
    found = set()
    centers = []
    for center in (0, 1, nonsquare):
        mandatory = residues | {(center - x) % p for x in residues}
        counts = [int(x in mandatory) for x in range(p)]
        fixed = center * pow(2, -1, p) % p
        counts[fixed] += int(fixed in mandatory)
        deficit = 2 ** k - sum(counts)
        if deficit < 0:
            centers.append(dict(center=center,checked=0,reflection_excluded=True))
            continue
        if deficit % 2:
            raise ValueError('bad multiset parity')
        orbits = []
        seen = set()
        for x in range(p):
            if x not in seen:
                y = (center - x) % p
                orbits.append((x, y))
                seen.update((x, y))
        checked = 0
        for extra in combinations_with_replacement(range(len(orbits)), deficit // 2):
            candidate = counts[:]
            for index in extra:
                x, y = orbits[index]
                candidate[x] += 1
                candidate[y] += 1
            result = reconstruct(candidate, p, k, center)
            if result is not None:
                found.add(result)
            checked += 1
        if checked != comb(len(orbits) + deficit // 2 - 1, deficit // 2):
            raise ValueError('missing multiset candidates')
        centers.append(dict(center=center,checked=checked,reflection_excluded=False))
    expected = {(tuple(c['weights']),c['offset']) for c in record['recovered_covers']}
    if found != expected:
        raise ValueError('independent formal-series reconstruction disagrees')
    return dict(modulus=p,width=k,complete=True,centers=centers,
                exact_covers=[dict(weights=list(w),offset=a) for w,a in sorted(found)],
                minimum_output_width_proved=k + int(not found),
                upper_bound_at_next_width_is_full_binary=not found,
                no_QUBO_feasibility_claim=True)


def run(source, output):
    began = time.monotonic()
    producer = json.loads(source.read_text())
    records = []
    for record in producer['records']:
        records.append(audit_record(record))
        atomic_json(output,dict(status='moment_cover_audit_in_progress',records=records))
    report = dict(status='moment_cover_independent_formal_series_audit_complete',
                  source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                  records=records,seconds=time.monotonic()-began,
                  source_producer_module_not_imported=True,
                  no_QUBO_or_uniform_linear_compiler_claim=True)
    atomic_json(output, report)
    print([(r['modulus'],len(r['exact_covers'])) for r in records],flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    run(args.source,args.output)

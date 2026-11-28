"""Exact rational witness for a native LP neighborhood, not global positivity."""
from pathlib import Path
from math import gcd
from functools import reduce
import argparse
import hashlib
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json, features
from scripts.synthesize_native_zero_basis import nearby_words, near_energies


def reconstruct(point, reduced_rows, pivot_columns, rref_denominator, scale=1.02, precision=10**6):
    q = np.asarray(point, dtype=float)
    R = np.asarray(reduced_rows, dtype=np.int64)
    pivots = list(pivot_columns)
    d = len(q)
    free = [j for j in range(d) if j not in pivots]
    if (R.shape != (len(pivots), d) or not 1 <= rref_denominator <= 256
            or not np.all(np.isfinite(q)) or np.max(np.abs(q), initial=0) > 128
            or not 1 < scale <= 2 or precision != 10**6
            or np.max(np.abs(R), initial=0) > 10**6
            or not np.array_equal(R[:, pivots], rref_denominator*np.eye(len(pivots), dtype=np.int64))):
        raise ValueError('bounded certified native RREF and numerical point required')
    small = np.rint(q[free]*scale*precision).astype(np.int64)
    numerators = np.zeros(d, dtype=np.int64)
    numerators[free] = rref_denominator*small
    numerators[pivots] = -R[:, free]@small
    denominator = rref_denominator*precision
    common = reduce(gcd, map(int, numerators), denominator)
    return numerators//common, denominator//common


def run(source, kernel, saturation, output):
    began = time.monotonic()
    raw = source.read_bytes()
    p, k, s = json.loads(raw), json.loads(kernel.read_text()), json.loads(saturation.read_text())
    kernel_hash = hashlib.sha256(kernel.read_bytes()).hexdigest()
    if (output.exists() or p['kernel_sha256'] != kernel_hash or s['kernel_sha256'] != kernel_hash
            or not p.get('numeric_coefficients') or p['physical_native_bits'] != 40
            or p['complete_good_zero_words'] != k['complete_good_zero_words']):
        raise ValueError('fresh same-chart native40 continuous checkpoint required')
    numerators, denominator = reconstruct(p['numeric_coefficients'], s['integer_reduced_rows'], s['pivot_columns'], s['RREF_denominator'])
    if sum(map(abs, numerators)) >= 1 << 60:
        raise ValueError('exact integer energy bound exceeded')
    zeros, words = k['complete_good_zero_words'], p['invalid_words']
    _, Z = features(zeros, 40)
    _, F = features(words, 40)
    if np.any(Z.astype(np.int64)@numerators) or np.any(F.astype(np.int64)@numerators < denominator):
        raise ValueError('rational reconstruction failed original graph or retained cuts')
    _, invalid = nearby_words(zeros, 40)
    energies = near_energies(numerators, 40, zeros)
    if np.any(energies[invalid] < denominator):
        raise ValueError('rational reconstruction failed complete radius-two neighborhood')
    report = dict(status='exact_rational_all_radius_two_and_retained_word_witness',
                  source_checkpoint_sha256=hashlib.sha256(raw).hexdigest(), kernel_sha256=kernel_hash,
                  saturation_sha256=hashlib.sha256(saturation.read_bytes()).hexdigest(),
                  numerator_coefficients=list(map(int, numerators)), denominator=int(denominator),
                  source_numeric_coefficients=p['numeric_coefficients'], scale=1.02,
                  physical_native_bits=40, complete_good_zero_words=zeros, retained_invalid_words=words,
                  all_good_zero_equations_exact=True, all_retained_inequalities_exact=True,
                  all_radius_two_inequalities_exact=True,
                  minimum_retained_energy_numerator=int(np.min(F.astype(np.int64)@numerators)),
                  minimum_radius_two_energy_numerator=int(np.min(energies[invalid])),
                  max_coefficient_numerator=int(np.max(np.abs(numerators))),
                  maxQ_approx=float(np.max(np.abs(numerators))/denominator),
                  NOT_an_integer_coefficient_or_global_certificate=True, public_catalog_mutated=False,
                  seconds=time.monotonic()-began)
    atomic_json(output, report)
    print(report['status'], report['maxQ_approx'], report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('source', 'kernel', 'saturation', 'output'):
        p.add_argument('--'+name, type=Path, required=True)
    a = p.parse_args()
    run(a.source, a.kernel, a.saturation, a.output)

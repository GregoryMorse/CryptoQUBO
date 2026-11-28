"""Independent exact monomial replay; deliberately no flip-energy identity."""
from pathlib import Path
from itertools import combinations
import argparse
import hashlib
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.audit_full_native_coefficients import design
from scripts.polish_streaming_fixed_leaf import atomic_json


def audit(numerators, denominator, n, zeros, retained):
    if (not 1 <= n <= 40 or not 1 <= len(zeros) <= 2048 or len(retained) > 30000
            or len(set(zeros)) != len(zeros) or type(denominator) is not int or denominator < 1
            or len(numerators) != n*(n+1)//2+1 or any(type(v) is not int for v in numerators)
            or sum(map(abs, numerators)) >= 1 << 60):
        raise ValueError('bounded exact rational native witness required')
    zero_set = set(zeros)
    if any(type(w) is not int or not 0 <= w < 1 << n for w in (*zeros, *retained)) or zero_set & set(retained):
        raise ValueError('literal disjoint good and invalid domains required')
    q = np.asarray(numerators, dtype=np.int64)
    if np.any(design(zeros, n)@q):
        raise ValueError('a required zero was changed')
    min_retained = None
    for start in range(0, len(retained), 4096):
        E = design(retained[start:start+4096], n)@q
        if np.any(E < denominator):
            raise ValueError('retained word violates exact rational gap')
        min_retained = int(E.min()) if min_retained is None else min(min_retained, int(E.min()))
    flips = [1 << i for i in range(n)]+[(1 << i) | (1 << j) for i, j in combinations(range(n), 2)]
    masks = np.asarray(flips, dtype=np.uint64)
    checked, minimum = 0, None
    for start in range(0, len(zeros), 16):
        words = (np.asarray(zeros[start:start+16], dtype=np.uint64)[:, None] ^ masks[None, :]).ravel()
        E = design(words, n)@q
        invalid = np.asarray([int(w) not in zero_set for w in words], dtype=bool)
        if np.any(E[~invalid]) or np.any(E[invalid] < denominator):
            raise ValueError('literal changed-word monomial energy violates neighborhood')
        if np.any(invalid):
            value = int(E[invalid].min())
            minimum = value if minimum is None else min(minimum, value)
        checked += len(words)
    return dict(literal_neighborhood_words_with_duplicates=checked, all_original_zero_equations_exact=True,
                all_retained_word_gaps_exact=True, all_literal_radius_two_word_gaps_exact=True,
                minimum_retained_energy_numerator=min_retained, minimum_radius_two_energy_numerator=minimum,
                no_producer_gradient_or_flip_energy_routine_imported=True, global_positivity_NOT_proved=True)


def run(source, output):
    began = time.monotonic()
    if output.exists():
        raise ValueError('fresh independent audit output required')
    raw = source.read_bytes()
    d = json.loads(raw)
    report = audit(d['numerator_coefficients'], d['denominator'], d['physical_native_bits'],
                   d['complete_good_zero_words'], d['retained_invalid_words'])
    if report['minimum_retained_energy_numerator'] != d['minimum_retained_energy_numerator'] or report['minimum_radius_two_energy_numerator'] != d['minimum_radius_two_energy_numerator']:
        raise ValueError('producer and literal monomial minima differ')
    report.update(status='rational_native_neighborhood_independently_verified_by_literal_monomials',
                  source_sha256=hashlib.sha256(raw).hexdigest(), seconds=time.monotonic()-began,
                  catalog_mutated=False, NOT_a_global_or_integer_coefficient_certificate=True)
    atomic_json(output, report)
    print(report['status'], report['literal_neighborhood_words_with_duplicates'], report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    run(a.source, a.output)

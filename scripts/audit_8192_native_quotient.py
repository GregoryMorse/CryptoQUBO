"""Recover the current smaller8192 benchmark fairly, then audit it from scratch."""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
import numpy as np
from sat_qubo.modular_cache import load_modular_cache, _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import quotient_candidate, complement_shared_leaf, inverse_leaf_fingerprint, metrics
from compiler.free_high_orbit_proof import verify
from scripts.polish_streaming_fixed_leaf import atomic_json


def mapped_words(entry, parent):
    result = []
    for a, b, _ in entry[5]:
        old = int(a) | (int(b) << len(entry[2])); word = 0; assigned = {}
        for j, (axis, base, sign) in enumerate(parent['aliases']):
            value = old >> j & 1
            if axis is None:
                if value != base:
                    raise ValueError('source fixed-coordinate proposal changed')
                continue
            bit = (value - base) * sign
            if bit not in (0, 1) or axis in assigned and assigned[axis] != bit:
                raise ValueError('source alias proposal changed')
            assigned[axis] = bit; word |= bit << axis
        result.append(word)
    return sorted(set(result))


def choose_gauge(parent, words):
    n = parent['variables']; c, linear, pairs = _zero_auxiliary_terms(parent['coefficients'], n)
    adjacency = np.zeros((n, n), dtype=np.int64)
    for (i, j), v in pairs.items():
        adjacency[i, j] = adjacency[j, i] = v
    pair_max = max(map(abs, pairs.values()), default=0); pair_nnz = sum(bool(v) for v in pairs.values()); pair_l1 = sum(map(abs, pairs.values()))
    gauges = sorted(set(words) | {word ^ (1 << i) for word in words for i in range(n)})
    best = None
    for start in range(0, len(gauges), 4096):
        selected = np.asarray(gauges[start:start + 4096], dtype=np.uint64)
        bits = ((selected[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
        fields = np.asarray(linear) + bits @ adjacency
        energy = c + bits @ np.asarray(linear) + (bits * (fields - np.asarray(linear))).sum(axis=1) // 2
        radius = np.maximum(pair_max, np.maximum(np.abs(fields).max(axis=1), np.abs(energy)))
        nnz = pair_nnz + np.count_nonzero(fields, axis=1) + (energy != 0)
        l1 = pair_l1 + np.abs(fields).sum(axis=1) + np.abs(energy)
        i = int(np.lexsort((selected, l1, nnz, radius))[0]); score = (int(radius[i]), int(nnz[i]), int(l1[i]), int(selected[i]))
        if best is None or score < best:
            best = score
    return best, len(gauges)


def run(output, seconds=150):
    if output.exists():
        raise ValueError('fresh immutable current8192 quotient audit required')
    entry = load_modular_cache()[8192, 1, False]; parent = quotient_candidate(8192, entry)
    score, count = choose_gauge(parent, mapped_words(entry, parent)); point = complement_shared_leaf(parent, score[-1])
    _, linear, pairs = _zero_auxiliary_terms(point['coefficients'], point['variables'])
    free = [i for i in range(point['variables']) if not linear[i] and not any(v for (a, b), v in pairs.items() if i in (a, b))]
    point['free_high_orbit'] = dict(format='cryptoqubo.free-high-binary-orbit.v1', free_axes=free)
    point['source_variable_count_meaning'] = 'current legacy disjoint width before constant/forced-alias restriction'
    point['source_coordinate_proposal'] = dict(source_fingerprint=inverse_leaf_fingerprint(parent))
    print('CURRENT_QUOTIENT_CONSTRUCTED', point['variables'], metrics(point), 'gauges', count, 'free', free, flush=True)
    began = time.monotonic(); point['verification'] = verify(point, deadline=began + seconds); point['metrics'] = metrics(point)
    report = dict(status='finite_current8192_native_quotient_independently_verified',
        verified_candidate_parent_portfolio=[parent], records=[dict(candidate=point)],
        source_legacy_entry=entry, source_parent=parent, zero_neighborhood_gauges_tested=count,
        gauge_score=score, public_catalog_mutated=False, uniform_linear_recurrence_proved=False,
        audit_seconds=time.monotonic() - began)
    atomic_json(output, report)
    print('CURRENT_QUOTIENT_VERIFIED', point['metrics'], point['verification']['unit_pairs'], flush=True)
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True); p.add_argument('--seconds', type=float, default=150)
    p.add_argument('--controls', type=Path, required=True); a = p.parse_args()
    import xml.etree.ElementTree as ET
    suites = list(ET.parse(a.controls).getroot().iter('testsuite'))
    if not suites or any(int(s.get('errors', '0')) or int(s.get('failures', '0')) for s in suites):
        raise ValueError('passing free-orbit/native-core controls required')
    run(a.output, a.seconds)

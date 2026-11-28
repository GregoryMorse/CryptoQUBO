"""Solve-free replay of the whole declared count-prefix/top-bit family.

Dense witnesses are checked by integer matrix multiplication,independent
of their bit-count construction. Sparse witnesses use Python integer
column sums. No optimization solver is called by this audit.
"""
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.threshold_trade_cache import TradeCache
from compiler.current_care_technology import pack
from scripts.probe_multioutput_count_top import source
from scripts.current_cell_source import EXPECTED
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint, SHARED_CATALOG


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh pinned solve-free family audit required')
    started = time.monotonic(); base = ROOT/'research_results/compact_campaign_20261001'
    _current, parent, B, carry, counts = source(32768); n = parent['variables']
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    high_path = base/'round2208/high_bits.json'; high = json.loads(high_path.read_bytes())
    if high['parent_fingerprint'] != inverse_leaf_fingerprint(parent):
        raise ValueError('high-bit forms use another complete parent frame')
    counts += [v['result']['form'] for v in high['records'] if v['result']['form'] is not None]
    canonical = lambda f: min(tuple(f), (3-f[0], *[-v for v in f[1:]]))
    forms = sorted(set(map(canonical, counts)),
                   key=lambda f:(max(map(abs, f)), sum(map(abs, f)), sum(v != 0 for v in f), f))
    cache = TradeCache(maximum_per_key=16); cache.set_features(A); receipts = {}
    for number in (2230, 2232):
        path = base/f'round{number}/augmented32768.json'; saved = json.loads(path.read_bytes())
        if (saved['parent_fingerprint'] != inverse_leaf_fingerprint(parent)
                or saved['prefix_forms'] != [list(f) for f in forms]
                or saved.get('seconds') is None or saved['best'] is not None):
            raise ValueError('terminal source-identical exact certificate library required')
        receipts[str(path.relative_to(ROOT))] = sha(path)
        for record in saved['exact_trade_cache_library']:
            cache.add(tuple(record['key']), record)
    full = (1 << len(B))-1; physical = [full, *map(pack, B.T)]; affine = BinarySpan(tuple(physical)); known = {}
    for f in forms:
        S = A @ np.asarray(f, dtype=np.int64)
        if np.any((S < 0) | (S > 3)):
            raise ValueError('prefix count failed independent complete-care range')
        col = pack(S//2); label = affine.reduce(col)[0]
        if label:
            known.setdefault(label, (f, col))
    cases = [('whole_carry', carry)]
    cases += [(f'physical_phase_{i}', carry ^ physical[i+1]) for i in range(n)]
    cases += [(f'known_count_{i}', carry ^ col) for i, (_f, col) in enumerate(known.values())]
    report = dict(status='solve_free_count_top_family_audit_running',
        source_catalog_sha256=EXPECTED, parent_fingerprint=inverse_leaf_fingerprint(parent),
        complete_parent_rows=len(B), prefix_forms=[list(f) for f in forms],
        certificate_receipts_sha256=receipts, records=[], uncovered=[], solver_calls_in_audit=0,
        catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='These110literal count prefixes and raw/one-axis/one-known-count label phases,with prefix coefficient0/1. '
              'Strict threshold nonexistence for these labels on these augmented features,at ANY count width. '
              'Not all output phases,all coordinate systems,multi-output parity signals,or arbitrary QUBOs.')
    atomic_json(output, report)
    for index, f in enumerate(forms):
        h_values = (A @ np.asarray(f, dtype=np.int64))//2; h = pack(h_values)
        augmented = np.column_stack((A, h_values)); cache.set_features(augmented)
        row = dict(prefix_index=index, cases=0, dense_exact=0, sparse_exact=0, uncovered=0)
        seen = set()
        for name, base_truth in cases:
            for gamma in (0, 1):
                truth = base_truth ^ (h if gamma else 0); truth = min(truth, truth ^ full)
                if truth in seen:
                    continue
                seen.add(truth); row['cases'] += 1
                H = np.unpackbits(np.frombuffer(truth.to_bytes((len(B)+7)//8, 'little'), dtype=np.uint8),
                                  bitorder='little')[:len(B)].astype(np.int64)
                proof = cache.find(H, (name, gamma))
                if proof is None:
                    row['uncovered'] += 1
                    report['uncovered'].append(dict(prefix_index=index, name=name, gamma=gamma))
                    continue
                if proof.get('kind') == 'exact_equal_class_feature_means':
                    n0, n1 = proof['class_sizes']; weights = np.where(H == 0, n1, -n0)
                    if int(weights.sum()) or np.any(weights @ augmented):
                        raise ValueError('dense class-mean witness failed independent integer matrix replay')
                    if np.any(weights*(2*H-1) >= 0):
                        raise ValueError('dense row signs do not contradict a strict separator')
                    row['dense_exact'] += 1
                else:
                    indices, weights = proof['indices'], proof['signed_coefficients']
                    if sum(weights) or any(w*(2*int(H[i])-1) >= 0 for i, w in zip(indices, weights)):
                        raise ValueError('sparse trade has incorrect exact label signs or constant')
                    if any(sum(w*int(augmented[i, j]) for i, w in zip(indices, weights))
                           for j in range(augmented.shape[1])):
                        raise ValueError('sparse trade failed independent Python-integer feature replay')
                    row['sparse_exact'] += 1
        report['records'].append(row); atomic_json(output, report)
    report.update(status=('exact_DECLARED_count_top_family_independently_verified'
                          if not report['uncovered'] else 'finite_count_top_certificate_audit_HAS_uncovered_cases'),
        prefixes_verified=len(report['records']), label_cases=sum(r['cases'] for r in report['records']),
        dense_cases=sum(r['dense_exact'] for r in report['records']),
        sparse_cases=sum(r['sparse_exact'] for r in report['records']),
        seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('COUNT_TOP_AUDIT', report['status'], 'cases', report['label_cases'],
          'uncovered', len(report['uncovered']), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    a = parser.parse_args(); run(a.output.resolve())

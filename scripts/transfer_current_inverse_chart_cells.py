"""Reuse alternate35-parent cells on the PRIMARY35 chart by unit-pair transport."""
from pathlib import Path
import argparse
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.inverse_chart_cell_transport import align, transfer
from compiler.zero_chart_dyadic_lift import chart
from compiler.current_care_technology import pack
from compiler.count_bank_cover import minimum_up_to_six
from compiler.general_count_dyadic_lift import construct, attach, verify
from compiler.certified_cell_gauge import zero_word_gauge_choice, gauged_lift
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.probe_current_parity_majority_macros import load_source
from scripts.current_cell_source import EXPECTED
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, inverse_leaf_fingerprint, verify_shared_leaf_certificate, metrics, shared_leaf_rank


def run(output):
    if output.exists():
        raise ValueError('fresh actual-source cell transport receipt required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 3
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('allthree coordinate-transport native controls required')
    started = time.monotonic(); source = load_source(32768)
    target = compile_shared_inverse_leaf(16384); current = compile_shared_inverse_leaf(32768)
    target['verification'] = verify_shared_leaf_certificate(target)
    words, physical, carry = chart(target); n = target['variables']
    raw = np.asarray(words, dtype=np.uint64)
    B = ((raw[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    permutation = align(source['parent'], source['B'], target, B)
    report = dict(status='current_inverse_chart_transport_running', source_catalog_sha256=EXPECTED,
        source_parent_fingerprint=inverse_leaf_fingerprint(source['parent']),
        target_parent_fingerprint=inverse_leaf_fingerprint(target), complete_unit_pairs=len(B),
        source_files_sha256=source['source_hashes'],
        exact_decoded_inverse_pair_bijection_verified=True, coordinate_indices_NOT_assumed_to_match=True,
        catalog_mutated=False, uniform_linear_compiler_proved=False)
    atomic_json(output, report)
    Boolean = transfer(source['B'], B, permutation, [w['form'] for w in source['wires']], maximum_value=1)
    counts = transfer(source['B'], B, permutation, [f['form'] for f in source['fields']], maximum_value=3)
    report.update(Boolean=Boolean, counts=counts)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B)); affine = BinarySpan(((1 << len(B))-1, *physical))
    labels = {}; score = lambda f: (max(map(abs, f)), sum(map(abs, f)), tuple(f))
    for row in counts['accepted']:
        f = row['form']; values = A @ np.asarray(f, dtype=np.int64)
        label = affine.reduce(pack(values//2))[0]
        if label and (label not in labels or score(f) < score(labels[label])):
            labels[label] = f
    wanted = affine.reduce(carry)[0]; report['distinct_nonaffine_count_labels'] = len(labels)
    report['target_in_transported_count_span'] = not bool(BinarySpan(tuple(labels)).reduce(wanted)[0])
    candidate = None
    if 1 <= len(labels) <= 64:
        coverage = minimum_up_to_six(tuple(labels), wanted); report['coverage'] = coverage
        if coverage['selected'] is not None:
            forms = [list(labels.values())[i] for i in coverage['selected']]
            output_truth = 0
            for f in forms:
                output_truth ^= pack((A @ np.asarray(f, dtype=np.int64))//2)
            rem, phase = affine.reduce(carry ^ output_truth)
            if rem:
                raise ValueError('transported count cover failed FULL target arithmetic carry replay')
            raw_child = attach(target, construct(target, forms, [phase >> i & 1 for i in range(n+1)]))
            proof = verify(target, raw_child)
            gauge, _ = zero_word_gauge_choice(raw_child, proof['all_zero_words'])
            candidate = gauged_lift(raw_child, gauge); candidate['metrics'] = metrics(candidate)
            public = verify_shared_leaf_certificate(candidate)
            report.update(point=candidate, public_verification=public,
                genuine_improvement=shared_leaf_rank(candidate) < shared_leaf_rank(current))
    report['status'] = ('PUBLIC_API_VERIFIED_transported_count_cover' if candidate is not None
                        else 'finite_inverse_chart_cell_transport_completed_NO_leaf_gain')
    report['seconds'] = time.monotonic()-started; atomic_json(output, report)
    print('CHART_TRANSPORT','Boolean',len(Boolean['accepted']),'counts',len(counts['accepted']),
          'labels',len(labels),'status',report['status'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); run(a.output.resolve())

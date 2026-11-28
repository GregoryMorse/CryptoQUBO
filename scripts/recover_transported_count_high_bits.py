"""Free the transported LOW labels;fit only the semantic count high bit."""
from pathlib import Path
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.integer_count_range import prepare, fit_prescribed_high_bit
from compiler.inverse_chart_cell_transport import align
from compiler.current_care_technology import pack
from compiler.zero_chart_dyadic_lift import chart
from compiler.count_bank_cover import minimum_up_to_six
from compiler.general_count_dyadic_lift import construct, attach, verify
from compiler.certified_cell_gauge import zero_word_gauge_choice, gauged_lift
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.probe_current_parity_majority_macros import load_source
from scripts.current_cell_source import EXPECTED
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, inverse_leaf_fingerprint, verify_shared_leaf_certificate, metrics, shared_leaf_rank


def run(output):
    if output.exists():
        raise ValueError('fresh prescribed-high-bit transport receipt required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 2
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('both integer-positive/fractional-rejection controls required')
    started = time.monotonic(); source = load_source(32768)
    parent = compile_shared_inverse_leaf(16384); current = compile_shared_inverse_leaf(32768)
    parent['verification'] = verify_shared_leaf_certificate(parent)
    words, physical, carry = chart(parent); n = parent['variables']; raw = np.asarray(words, dtype=np.uint64)
    B = ((raw[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B)); problem = prepare(B)
    permutation = align(source['parent'], source['B'], parent, B)
    previous = ROOT/'research_results/compact_campaign_20261001/round2204/transport.json'
    saved = json.loads(previous.read_bytes())
    if saved['target_parent_fingerprint'] != inverse_leaf_fingerprint(parent) or saved['source_catalog_sha256'] != EXPECTED:
        raise ValueError('source-pinned transfer frame changed')
    affine = BinarySpan(((1 << len(B))-1, *physical)); full = (1 << len(B))-1
    unpack = lambda word: np.unpackbits(np.frombuffer(word.to_bytes((len(B)+7)//8, 'little'), dtype=np.uint8),
                                       bitorder='little')[:len(B)].astype(np.int64)
    targets = []; forms = [row['form'] for row in saved['counts']['accepted']]
    for kind, original, accepted, maximum in (
            ('count_high', [f['form'] for f in source['fields']], saved['counts']['accepted'], 3),
            ('Boolean_as_high', [w['form'] for w in source['wires']], saved['Boolean']['accepted'], 1)):
        kept = {row['source_index'] for row in accepted}
        for i, f in enumerate(original):
            if i not in kept:
                values = source['A'] @ np.asarray(f, dtype=np.int64)
                high = (values//2 if maximum == 3 else values)[permutation]
                targets.append((kind+':'+str(i), pack(high)))
    targets.append(('whole_next_carry', carry))
    labels = {}
    for f in forms:
        high = pack((A @ np.asarray(f, dtype=np.int64))//2); label = affine.reduce(high)[0]
        if label:
            labels.setdefault(label, (f, high))
    for label, (f, high) in labels.items():
        targets.append(('next_carry_XOR_known_count:'+str(label.bit_count()), carry ^ high))
    report = dict(status='prescribed_high_bit_transport_running', source_catalog_sha256=EXPECTED,
        parent_fingerprint=inverse_leaf_fingerprint(parent), source_parent_fingerprint=inverse_leaf_fingerprint(source['parent']),
        previous_transport_sha256=sha(previous), records=[], recovered_new_forms=[], point=None,
        catalog_mutated=False, native_LP_or_MIP_negative_IS_NOT_exact_exclusion=True)
    atomic_json(output, report); seen = set(); solve_started = time.monotonic()
    import gurobipy as gp
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        for name, word in targets:
            key = min(word, word ^ full)
            if key in seen or time.monotonic()-solve_started >= 85:
                continue
            seen.add(key); result = fit_prescribed_high_bit(problem, unpack(word), env, seconds=.8)
            report['records'].append(dict(name=name, high_bit_sha256=__import__('hashlib').sha256(word.to_bytes((len(B)+7)//8, 'little')).hexdigest(), result=result))
            if result['form'] is not None:
                f = result['form']; label = affine.reduce(pack((A @ np.asarray(f, dtype=np.int64))//2))[0]
                if label and label not in labels:
                    labels[label] = (f, pack((A @ np.asarray(f, dtype=np.int64))//2)); report['recovered_new_forms'].append(f)
            atomic_json(output, report)
    if 1 <= len(labels) <= 64:
        coverage = minimum_up_to_six(tuple(labels), affine.reduce(carry)[0]); report['coverage'] = coverage
        if coverage['selected'] is not None:
            chosen = [list(labels.values())[i][0] for i in coverage['selected']]; output_truth = 0
            for f in chosen:
                output_truth ^= pack((A @ np.asarray(f, dtype=np.int64))//2)
            rem, phase = affine.reduce(carry ^ output_truth)
            if rem:
                raise ValueError('high-bit transport cover failed complete carry replay')
            raw_child = attach(parent, construct(parent, chosen, [phase >> i & 1 for i in range(n+1)]))
            proof = verify(parent, raw_child); gauge, _ = zero_word_gauge_choice(raw_child, proof['all_zero_words'])
            point = gauged_lift(raw_child, gauge); point['metrics'] = metrics(point)
            public = verify_shared_leaf_certificate(point)
            report.update(point=point, public_verification=public,
                          genuine_improvement=shared_leaf_rank(point) < shared_leaf_rank(current))
    report.update(status=('PUBLIC_API_VERIFIED_recovered_high_bit_cover' if report['point'] is not None
                          else 'finite_prescribed_high_bit_transport_finished_NO_leaf_gain'),
                  seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('COUNT_HIGH_BITS', report['status'], 'targets', len(report['records']),
          'new_forms', len(report['recovered_new_forms']), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); run(a.output.resolve())

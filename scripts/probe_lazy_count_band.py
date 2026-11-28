"""Full-care LP-first sign learning; no prescribed two-output truth table.

Replace seven, five, or three current carry states by a two-bit count.
The equal-weight redundant version is tried before the binary version.
Every prospective reduction still needs typed whole-leaf compilation.
"""
from pathlib import Path
from itertools import combinations
import argparse
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.lazy_count_band_master import learn, five_input_redundant_cell
from compiler.affine_count_circuit import literal
from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate, inverse_leaf_fingerprint
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json


def count_columns(cells, B):
    columns = []
    for cell in cells:
        total = np.zeros(len(B), dtype=np.int64)
        for j, port in enumerate(cell['inputs']):
            port = literal(port, cell['phase'] >> j & 1)
            values = np.full(len(B), port['constant'], dtype=np.int64)
            for i, v in port['terms']:
                values += v*B[:, i]
            if np.any((values != 0) & (values != 1)):
                raise ValueError('non-Boolean input on complete parent care')
            total += values
        columns.append(total//2)
    return columns


def run(output, seconds):
    if output.exists() or not 10 <= seconds <= 150:
        raise ValueError('fresh bounded active-band scout required')
    source = ROOT/'research_results/compact_campaign_20261001/round1964/compact.json'
    oldpath = ROOT/'research_results/compact_campaign_20261001/round1962/flat32768.json'
    if sha(source) != 'ca2a4416ae2893fb2b25a7fa0d26f090472d70a98423d21ede781d404a79cf23':
        raise ValueError('reviewed source changed')
    child = json.loads(source.read_bytes())['records'][1]['candidate']
    parent = child['affine_port_lift']['parent']
    proof = verify_shared_leaf_certificate(parent)
    words = np.asarray(proof['all_zero_words'], dtype=np.uint64)
    B = ((words[:, None] >> np.arange(parent['variables'], dtype=np.uint64)) & 1).astype(np.int64)
    cells = child['affine_port_lift']['cells']
    columns = count_columns(cells, B)
    old = json.loads(oldpath.read_bytes())['candidate']
    if inverse_leaf_fingerprint(old['affine_port_lift']['parent']) != inverse_leaf_fingerprint(parent):
        raise ValueError('old and new trades have different parents')
    delta = [a ^ b for a, b in zip(old['affine_port_lift']['phase'], child['affine_port_lift']['phase'])]
    gauge = (delta[0]+B@np.asarray(delta[1:], dtype=np.int64)) % 2
    if not np.array_equal(gauge, (sum(count_columns(old['affine_port_lift']['cells'], B)) % 2) ^ (sum(columns) % 2)):
        raise ValueError('trade gauge not exactly replayed')
    if sum(delta[1:]) % 2 != 1:
        raise ValueError('complement-odd trade gauge required')
    support = [{i for p in c['inputs'] for i, _ in p['terms']} for c in cells]
    groups = [tuple(range(7))]
    for size in (5, 3):
        groups.extend(sorted(combinations(range(7), size), key=lambda g: (len(set.union(*(support[i] for i in g))), g)))
    # A common physical gauge supplies a control without treating the known
    # trade's XOR as a generally free integer-affine Boolean wire.
    gauges = [(dict(kind='verified_trade', coefficients=delta), gauge), (dict(kind='physical', axis=0), B[:, 0])]
    report = dict(status='lazy_count_band_running', source_sha256=sha(source), care_rows=len(B),
                  parent_variables=parent['variables'], primitive=five_input_redundant_cell(),
                  cases=[], winner=None, catalog_mutated=False, uniform_linear_compiler_proved=False)
    atomic_json(output, report)
    import gurobipy as gp
    start = time.monotonic()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        for group in groups:
            if time.monotonic()-start >= seconds:
                break
            for descriptor, values in gauges:
                for family in ('redundant', 'binary'):
                    for polarity in (0, 1):
                        left = seconds-(time.monotonic()-start)
                        if left < .2:
                            break
                        target = (sum(columns[i] for i in group) % 2) ^ values ^ polarity
                        result = learn(B, target, env, family=family, seconds=min(3, left), coefficient_cap=16)
                        row = dict(group=list(group), output_gauge=descriptor, polarity=polarity, result=result,
                                   predicted_variables=parent['variables']+7-len(group)+2+1)
                        report['cases'].append(row)
                        if result['form'] is not None:
                            report['winner'] = row
                            break
                    if report['winner'] is not None:
                        break
                if report['winner'] is not None:
                    break
            atomic_json(output, report)
            if report['winner'] is not None:
                break
    report.update(status='finite_lazy_band_scout_finished', seconds=time.monotonic()-start,
                  actual_side_MILPs=sum(bool(r['result']['iterations']) for r in report['cases']),
                  negative_screens_NOT_exact_infeasibility=True,
                  positive_requires_typed_alias_aware_whole_leaf_compilation=True)
    atomic_json(output, report)
    print('LAZY_BAND', report['winner'], 'cases', len(report['cases']), 'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=90)
    args = p.parse_args()
    run(args.output, args.seconds)

"""Mixed transported counts and one/two free-readout cells on PRIMARY35."""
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
from compiler.count_cell_mixed_cover import best_cover
from compiler.zero_chart_dyadic_lift import chart
from compiler.butterfly_rewriter import program_for
from compiler.general_count_dyadic_lift import construct, attach, verify
from compiler.certified_cell_gauge import zero_word_gauge_choice, gauged_lift
from scripts.current_cell_source import EXPECTED
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, inverse_leaf_fingerprint, verify_shared_leaf_certificate, metrics, shared_leaf_rank


def run(output):
    if output.exists():
        raise ValueError('fresh actual-source mixed-cover receipt required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 2
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('both exact BFS/mixed-cover native controls required')
    started = time.monotonic(); parent = compile_shared_inverse_leaf(16384); current = compile_shared_inverse_leaf(32768)
    parent['verification'] = verify_shared_leaf_certificate(parent)
    words, _, carry = chart(parent); n = parent['variables']; raw = np.asarray(words, dtype=np.uint64)
    B = ((raw[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    source = ROOT/'research_results/compact_campaign_20261001/round2204/transport.json'
    saved = json.loads(source.read_bytes())
    if saved['source_catalog_sha256'] != EXPECTED or saved['target_parent_fingerprint'] != inverse_leaf_fingerprint(parent):
        raise ValueError('transported cell receipt belongs to another actual target chart')
    counts = [row['form'] for row in saved['counts']['accepted']]
    wires = [row['form'] for row in saved['Boolean']['accepted']]
    wires += [[0]+[int(i == j) for j in range(n)] for i in range(n)]
    for atom in program_for(parent)['atoms']:
        if atom['kind'] == 'integer_root':
            f = [atom['form']['constant']]+[0]*n
            for i, value in atom['form']['terms']:
                f[i+1] += value
            wires.append(f)
    report = dict(status='transported_mixed_count_cell_cover_running', source_catalog_sha256=EXPECTED,
        parent_fingerprint=inverse_leaf_fingerprint(parent), source_receipt_sha256=sha(source),
        complete_parent_rows=len(B), catalog_mutated=False, uniform_linear_compiler_proved=False)
    atomic_json(output, report)
    result = best_cover(B, carry, counts, wires, maximum_outputs=6, seconds=145); report['result'] = result
    if result['best'] is None:
        report['status'] = result['status']
    else:
        best = result['best']; forms = [result['count_forms'][i] for i in best['count_indices']]
        for cell in best['cells']:
            parts = [result['wire_forms'][i] for i in cell['wire_indices']]
            forms.append([sum(f[j] for f in parts) for j in range(n+1)])
        raw_child = attach(parent, construct(parent, forms, best['phase']))
        proof = verify(parent, raw_child); gauge, _ = zero_word_gauge_choice(raw_child, proof['all_zero_words'])
        point = gauged_lift(raw_child, gauge); point['metrics'] = metrics(point)
        public = verify_shared_leaf_certificate(point)
        report.update(status='PUBLIC_API_VERIFIED_transported_mixed_cover', point=point,
            public_verification=public, genuine_improvement=shared_leaf_rank(point) < shared_leaf_rank(current))
    report['seconds'] = time.monotonic()-started; atomic_json(output, report)
    print('MIXED_COUNT_CELLS', report['status'], 'cost', result['best_output_cost'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); run(a.output.resolve())

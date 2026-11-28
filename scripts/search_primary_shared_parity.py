"""Primary35-parent whole-carry circuit:one parity intermediate reused globally."""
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
from compiler.shared_parity_gate_mapper import search
from compiler.zero_chart_dyadic_lift import chart
from compiler.butterfly_rewriter import program_for
from compiler.affine_count_circuit import expression
from compiler.general_count_dyadic_lift import construct as count_construct, attach as count_attach, verify as count_verify
from compiler.cascaded_port_dyadic_lift import construct as cascade_construct, attach as cascade_attach, verify as cascade_verify
from compiler.certified_cell_gauge import zero_word_gauge_choice, gauged_lift
from scripts.current_cell_source import EXPECTED
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    inverse_leaf_fingerprint, verify_shared_leaf_certificate, metrics, shared_leaf_rank)


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-pinned primary parent search required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 8
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('all shared-parity native controls required')
    started = time.monotonic(); parent = compile_shared_inverse_leaf(16384); current = compile_shared_inverse_leaf(32768)
    parent['verification'] = verify_shared_leaf_certificate(parent)
    words, _, carry = chart(parent); n = parent['variables']
    bits = np.asarray(words, dtype=np.uint64)
    B = ((bits[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    forms = [[0]+[int(i == j) for j in range(n)] for i in range(n)]
    for atom in program_for(parent)['atoms']:
        if atom['kind'] == 'integer_root':
            f = [atom['form']['constant']]+[0]*n
            for i, value in atom['form']['terms']:
                f[i+1] += value
            forms.append(f)
    source = ROOT/'research_results/compact_campaign_20261001/round2174/parent_carries.json'
    saved = json.loads(source.read_bytes())
    case = next(c for c in saved['cases'] if c['fingerprint'] == inverse_leaf_fingerprint(parent))
    edges = {tuple(p) for p in case['analysis']['representative']['edges']}
    code = sum(int((i, j) in edges) << k for k, (i, j) in enumerate((i, j) for i in range(n) for j in range(i+1, n)))
    report = dict(status='primary_shared_parity_search_running', source_catalog_sha256=EXPECTED,
        parent_fingerprint=inverse_leaf_fingerprint(parent), current_fingerprint=inverse_leaf_fingerprint(current),
        representative_source_sha256=sha(source), parent_variables=n, complete_parent_rows=len(B),
        catalog_mutated=False, uniform_linear_compiler_proved=False)
    atomic_json(output, report)
    result = search(B, carry, forms, code, maximum_outputs=current['variables']-n-2, seconds=100)
    report['result'] = result
    if result['witness'] is None:
        report['status'] = result['status']
    else:
        w = result['witness']; report['predicted_variables'] = n+w['physical_output_cost']+1
        report['circuit_intermediate_outputs'] = w['circuit_intermediate_outputs']
        if w['helper_input_indices'] is None:
            new_forms = [b['form'][:n+1] for b in w['network']['blocks']]
            if any(any(b['form'][n+1:]) for b in w['network']['blocks']):
                raise ValueError('parent-only count compilation has an unaccounted sequential dependency')
            raw = count_attach(parent, count_construct(parent, new_forms, w['phase']))
            proof = count_verify(parent, raw)
        else:
            actual = w['actual_input_forms']; virtual = w['virtual_readout_form']
            part = lambda f: expression(f[0], [(i, v) for i, v in enumerate(f[1:]) if v])
            prefix = [dict(inputs=[part(actual[i]) for i in w['helper_input_indices']], phase=0)]
            inputs = [*actual, virtual]
            cells = [dict(inputs=[part(inputs[i]) for i in cell['indices']], phase=0) for cell in w['cells']]
            raw = cascade_attach(parent, cascade_construct(parent, prefix, cells,
                                 [*w['phase'], w['prefix_count_phase']]))
            proof = cascade_verify(parent, raw)
            report['intermediate_decoder_convention'] = (
                'One physical circuit intermediate is counted explicitly. Existing cascade decoders '
                'give it nonzero residue weights;auxiliary_bits uses the LEGACY zero-in-both-decoders definition. '
                'Do NOT report that the circuit contains no helper.')
        gauge, _ = zero_word_gauge_choice(raw, proof['all_zero_words'])
        point = gauged_lift(raw, gauge); point['metrics'] = metrics(point)
        point['circuit_intermediate_outputs'] = w['circuit_intermediate_outputs']
        public = verify_shared_leaf_certificate(point)
        report.update(status='PUBLIC_API_VERIFIED_primary_shared_parity_gain', point=point,
            public_verification=public, genuine_improvement=shared_leaf_rank(point) < shared_leaf_rank(current))
    report['seconds'] = time.monotonic()-started; atomic_json(output, report)
    print('PRIMARY_SHARED_PARITY', report['status'], 'vars', report.get('predicted_variables'), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); run(a.output.resolve())

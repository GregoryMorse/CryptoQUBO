"""Mixed free-readout cells and cached counts on the actual embedded35parent.

Earlier transported mixed searches used the PRIMARY35parent instead. Do
not transfer those negatives across distinct complete zero charts.
"""
from pathlib import Path
import argparse
import sys
import time
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.count_cell_mixed_cover import best_cover
from compiler.general_count_dyadic_lift import construct, attach, verify
from compiler.certified_cell_gauge import zero_word_gauge_choice, gauged_lift
from scripts.probe_current_parity_majority_macros import load_source
from scripts.current_cell_source import EXPECTED
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, inverse_leaf_fingerprint, verify_shared_leaf_certificate, metrics, shared_leaf_rank,
)


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound embedded-parent mixed search required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) != 3
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('all three original/in-span exact mixed-cover controls required')
    started = time.monotonic()
    state = load_source(32768)
    parent, current = state['parent'], state['leaf']
    if inverse_leaf_fingerprint(parent) != '383293f1b9806c4eaefc579fb51d67c1cd770a26fbdd4d1f1bf1d30e8e2698f6':
        raise ValueError('actual embedded35parent required,not the primary35chart')
    report = dict(status='actual_embedded_mixed_count_cover_running', source_catalog_sha256=EXPECTED,
        parent_fingerprint=inverse_leaf_fingerprint(parent), current_fingerprint=inverse_leaf_fingerprint(current),
        source_files_sha256=state['source_hashes'], candidate=None, useful_candidate=None,
        catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='One/twoAND/MAJcells overALL supplied239integerBoolean readouts plusANYcachedcountcorrection. '
              'Actualembedded35parent,in-span carry;not transferredprimary35result,notallcircuits.')
    atomic_json(output, report)
    result = best_cover(state['B'], state['carry'], [list(f['form']) for f in state['fields']],
        [list(w['form']) for w in state['wires']], maximum_outputs=6, seconds=145)
    report['result'] = result
    if result['best'] is not None:
        best = result['best']
        forms = [result['count_forms'][i] for i in best['count_indices']]
        for cell in best['cells']:
            parts = [result['wire_forms'][i] for i in cell['wire_indices']]
            forms.append([sum(f[j] for f in parts) for j in range(parent['variables']+1)])
        raw = attach(parent, construct(parent, forms, best['phase']))
        proof = verify(parent, raw)
        gauge, census = zero_word_gauge_choice(raw, proof['all_zero_words'])
        child = gauged_lift(raw, gauge)
        child['verification'] = verify_shared_leaf_certificate(child)
        report.update(candidate_metrics=metrics(child), candidate_variables=child['variables'],
            candidate_fingerprint=inverse_leaf_fingerprint(child), gauge_census=census,
            portable_arithmetic_proof_verified=True)
        path = output.parent/'candidate.json'
        atomic_json(path, child)
        report['candidate'] = str(path.relative_to(ROOT))
        if shared_leaf_rank(child) < shared_leaf_rank(current):
            report['useful_candidate'] = dict(path=report['candidate'], variables=child['variables'], metrics=metrics(child))
    report.update(status=('PUBLIC_API_VERIFIED_embedded_mixed_gain_NEEDS_independent_admission' if report['useful_candidate'] else
                          'embedded_mixed_no_gain_IN_declared_budget'), seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('EMBEDDED_MIXED', report['status'], result['best_output_cost'],
          'iterator_complete', result['complete_iterator'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output.resolve())

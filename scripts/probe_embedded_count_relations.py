"""Apply arbitrary relation-port search to the ACTUAL embedded35parent."""
from pathlib import Path
import argparse
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.count_relation_ports import search
from compiler.current_care_technology import pack
from scripts.probe_current_parity_majority_macros import load_source
from scripts.current_cell_source import EXPECTED
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound embedded-parent relation checkpoint required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) != 10
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('all ten exact relation/integer-domain native controls required')
    started = time.monotonic()
    state = load_source(32768)
    parent, child, B = state['parent'], state['leaf'], state['B']
    if inverse_leaf_fingerprint(parent) != '383293f1b9806c4eaefc579fb51d67c1cd770a26fbdd4d1f1bf1d30e8e2698f6':
        raise ValueError('expected ACTUAL embedded35parent,not primary35or a silently substituted chart')
    forms = [list(f['form']) for f in state['fields']]
    wires = [list(w['form']) for w in state['wires']]
    remainder, known_coordinate = state['span'].reduce(state['carry'])
    if remainder:
        raise ValueError('current embedded child carry lost its known retained-count decoder')
    A = state['A']
    physical = [[0]+[int(i == j) for j in range(B.shape[1])] for i in range(3)]
    H = (((A @ forms[0]) == 3) & B[:, 0]).astype(np.int64) ^ B[:, 1]
    calibration = search(B, pack(H), [forms[0]], physical, seconds=3, maximum_positive=1)
    if not calibration['positives']:
        raise ValueError('actual embedded-parent functional positive control failed')
    report = dict(status='embedded_parent_count_relations_running', source_catalog_sha256=EXPECTED,
                  parent_fingerprint=inverse_leaf_fingerprint(parent), child_fingerprint=inverse_leaf_fingerprint(child),
                  parent_variables=parent['variables'], incumbent_variables=child['variables'],
                  source_files_sha256=state['source_hashes'], complete_parent_rows=len(B),
                  source_count_forms=len(forms), source_Boolean_readouts=len(wires),
                  current_known_count_output_cost=(known_coordinate >> (B.shape[1]+1)).bit_count(),
                  calibration=calibration, cases=[], functional_candidates=[], new_leaf=None,
                  catalog_mutated=False, uniform_linear_compiler_proved=False,
                  scope='Actual embedded parent only. Primary35negative receipts do not exclude this chart. '
                        'Functional positives still require small-cell QUBO synthesis and a portable full proof.')
    atomic_json(output, report)
    for blocks in (1, 2):
        result = search(B, state['carry'], forms, wires, seconds=110, maximum_positive=8, count_blocks=blocks)
        report['cases'].append(dict(count_blocks=blocks, result=result))
        report['functional_candidates'].extend(dict(count_blocks=blocks, **p) for p in result['positives'])
        atomic_json(output, report)
        if report['functional_candidates']:
            break
    report.update(status=('FULL_CARE_embedded_parent_functional_candidates_NEED_local_QUBOs' if report['functional_candidates'] else
                          'embedded_parent_finite_count_relation_banks_NO_collapse_NOT_global_exclusion'),
                  seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('EMBEDDED_RELATION', report['status'],
          'complete', [c['result']['complete_iterator'] for c in report['cases']],
          'functional_candidates', len(report['functional_candidates']), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    run(parser.parse_args().output.resolve())

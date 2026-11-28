"""Learn exact trade cuts for arbitrary count/two-port local relation tables."""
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
from compiler.count_relation_ports import search
from compiler.current_care_technology import pack
from scripts.probe_multioutput_count_top import source
from scripts.probe_current_parity_majority_macros import load_source
from scripts.current_cell_source import EXPECTED
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint


def run(output, *, count_blocks=1):
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound count-relation checkpoint required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    minimum_tests = 10 if count_blocks == 2 else 4
    if (sum(int(s.get('tests', 0)) for s in suites) < minimum_tests
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('all applicable prepared-group/trade/promise/integer-domain native controls required')
    started = time.monotonic()
    report = dict(status='count_relation_port_scout_running', source_catalog_sha256=EXPECTED,
                  calibration=[], cases=[], functional_candidates=[], new_leaf=None, count_blocks=count_blocks,
                  catalog_mutated=False, uniform_linear_compiler_proved=False,
                  scope='ANY function ofthe declared one/two known0..3counts andtwo verified Boolean readouts,moduloANY '
                        'old-coordinate affine phase. Exact group recognition/trade cuts,not QUBO admission. '
                        'A positive still needs a small multi-output relation cell and global nonnegative composition.')
    atomic_json(output, report)
    for modulus in (16384, 32768):
        current, parent, B, carry, forms = source(modulus)
        A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
        source_hashes = {}
        if modulus == 32768:
            path = ROOT/'research_results/compact_campaign_20261001/round2204/transport.json'
            transfer = json.loads(path.read_bytes())
            if transfer['target_parent_fingerprint'] != inverse_leaf_fingerprint(parent):
                raise ValueError('primary35Boolean port transport belongs to another parent')
            wires = [v['form'] for v in transfer['Boolean']['accepted']]
            source_hashes[str(path.relative_to(ROOT))] = sha(path)
            audit_path = ROOT/'research_results/compact_campaign_20261001/round2234/audit.json'
            audit = json.loads(audit_path.read_bytes())
            if audit['parent_fingerprint'] != inverse_leaf_fingerprint(parent):
                raise ValueError('110count bank belongs to another parent')
            forms = audit['prefix_forms']
            source_hashes[str(audit_path.relative_to(ROOT))] = sha(audit_path)
        else:
            state = load_source(modulus)
            if inverse_leaf_fingerprint(state['parent']) != inverse_leaf_fingerprint(parent) or not np.array_equal(state['B'], B):
                raise ValueError('raw29Boolean input bank is not on the exact same chart')
            wires = [list(w['form']) for w in state['wires']]
            source_hashes = state['source_hashes']
        # Native actual-chart control:the arbitrary truth table can depend
        # on a non-top-bit condition of the count plus a Boolean input.
        f = forms[0]
        S = A @ np.asarray(f)
        calibration_counts = [f]
        if count_blocks == 2:
            calibration_counts.append(forms[-1])
            other = A @ np.asarray(forms[-1])
            H = ((S == 3) & (other >= 2)).astype(np.int64) ^ B[:, 1]
        else:
            H = ((S == 3) & B[:, 0]).astype(np.int64) ^ B[:, 1]
        physical = [[0]+[int(i == j) for j in range(B.shape[1])] for i in range(min(3, B.shape[1]))]
        calibration = search(B, pack(H), calibration_counts, physical, seconds=3, maximum_positive=1,
                             count_blocks=count_blocks)
        report['calibration'].append(dict(modulus=modulus, result=calibration))
        atomic_json(output, report)
        if not calibration['positives']:
            report.update(status='count_relation_actual_chart_calibration_failed_NO_further_grind',
                          seconds=time.monotonic()-started)
            atomic_json(output, report)
            print('COUNT_RELATION', report['status'], flush=True)
            return
        result = search(B, carry, forms, wires, seconds=110, maximum_positive=8, count_blocks=count_blocks)
        case = dict(modulus=modulus, parent_fingerprint=inverse_leaf_fingerprint(parent),
                    current_fingerprint=inverse_leaf_fingerprint(current), source_files_sha256=source_hashes,
                    parent_variables=parent['variables'], incumbent_variables=current['variables'], result=result)
        report['cases'].append(case)
        report['functional_candidates'].extend(dict(modulus=modulus, **p) for p in result['positives'])
        atomic_json(output, report)
        if report['functional_candidates']:
            report['status'] = 'FULL_CARE_relation_port_candidates_NEED_local_QUBO_cells'
            break
    if not report['functional_candidates']:
        report['status'] = 'finite_count_relation_port_scout_NO_collapse_NOT_global_exclusion'
    report['seconds'] = time.monotonic()-started
    atomic_json(output, report)
    print('COUNT_RELATION', report['status'], 'functional_candidates', len(report['functional_candidates']),
          'exact_calls', sum(c['result']['exact_group_solve_calls'] for c in report['cases']),
          'cuts', sum(c['result']['learned_row_trades'] for c in report['cases']), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--count-blocks', type=int, choices=(1, 2), default=1)
    args = parser.parse_args()
    run(args.output.resolve(), count_blocks=args.count_blocks)

"""Feature-master Benders recognition of a genuinely multi-output carry cell."""
from pathlib import Path
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.feature_group_benders import search
from scripts.probe_current_parity_majority_macros import load_source
from scripts.current_cell_source import EXPECTED
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint


def run(output, four_counts_only=False):
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound feature-master checkpoint required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) != 22
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('all twentytwo group/cut/certificate native controls required')
    started = time.monotonic()
    state = load_source(32768)
    parent, B, target = state['parent'], state['B'], state['carry']
    seed_file = ROOT/'research_results/compact_campaign_20261001/round2268/triples.json'
    seeds = json.loads(seed_file.read_bytes())
    if seeds['parent_fingerprint'] != inverse_leaf_fingerprint(parent):
        raise ValueError('seed row trades use a different parent')
    rows = [c['rows'] for c in seeds['result']['cuts']]
    report = dict(status='feature_master_multicount_running', source_catalog_sha256=EXPECTED,
        parent_fingerprint=inverse_leaf_fingerprint(parent), source_files_sha256=state['source_hashes'],
        seed_certificate_sha256=sha(seed_file), seed_trades_replayed=len(rows), cases=[],
        functional_point=None, new_leaf=None, catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='Simultaneousthree-count plusone/twoBoolean readout selection,ANY local function plusANY oldphase. '
              'Not Sidon;functional recognition only,small-QUBO synthesis stillrequired beforecatalog admission.')
    atomic_json(output, report)
    configurations = [(4, 0)] if four_counts_only else [(3, 1), (3, 2)]
    for count_count, ports in configurations:
        result = search(B, target, [list(f['form']) for f in state['fields']],
            [] if not ports else [list(w['form']) for w in state['wires']],
            count_count=count_count, wire_count=ports, seconds=85, seed_trades=rows)
        report['cases'].append(dict(count_blocks=count_count, Boolean_ports=ports, result=result))
        atomic_json(output, report)
        if result['point'] is not None:
            report['functional_point'] = dict(count_blocks=count_count, Boolean_ports=ports, **result['point'])
            break
    report.update(status=('FULL_CARE_joint_features_NEED_local_relation_QUBO' if report['functional_point'] else
                          'feature_master_no_point_WITHIN_budget_NOT_global_exclusion'), seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('FEATURE_MASTER', report['status'],
          [(c['Boolean_ports'], c['result']['master_calls'], c['result']['status']) for c in report['cases']], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--four-counts-only', action='store_true')
    a = p.parse_args()
    run(a.output.resolve(), a.four_counts_only)

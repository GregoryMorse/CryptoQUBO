"""Replay embedded one/two-count exclusions,then test arbitrary THREE-count cells."""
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
from compiler.count_relation_certificate import replay as replay_pairs
from compiler.count_block_triples import search, replay
from compiler.current_care_technology import pack
from scripts.probe_current_parity_majority_macros import load_source
from scripts.current_cell_source import EXPECTED
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound triple-count checkpoint required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) != 12
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('all twelve triple/replay/integer-domain controls required')
    started = time.monotonic()
    state = load_source(32768)
    parent = state['parent']
    if inverse_leaf_fingerprint(parent) != '383293f1b9806c4eaefc579fb51d67c1cd770a26fbdd4d1f1bf1d30e8e2698f6':
        raise ValueError('reviewed actual embedded parent required')
    prior_path = ROOT/'research_results/compact_campaign_20261001/round2266/embedded.json'
    prior = json.loads(prior_path.read_bytes())
    if (prior['parent_fingerprint'] != inverse_leaf_fingerprint(parent)
            or prior['source_catalog_sha256'] != EXPECTED or prior['functional_candidates']):
        raise ValueError('source-identical negative embedded predecessor required')
    B, target = state['B'], state['carry']
    forms = [list(f['form']) for f in state['fields']]
    result = dict(status='embedded_three_count_scout_running', source_catalog_sha256=EXPECTED,
                  parent_fingerprint=inverse_leaf_fingerprint(parent), predecessor_sha256=sha(prior_path),
                  source_files_sha256=state['source_hashes'], predecessor_replay=[], calibration=None,
                  result=None, independent_replay=None, new_leaf=None, catalog_mutated=False,
                  uniform_linear_compiler_proved=False,
                  scope='ANY function ofthree DISTINCT known0..3count blocks plusANY old-coordinate parity. '
                        'No Boolean readout ports or count-bit-readout restriction. Functional points still need a QUBO cell.')
    atomic_json(output, result)
    for case in prior['cases']:
        result['predecessor_replay'].append(replay_pairs(B, target, case['result']))
        atomic_json(output, result)
    # Actual-chart calibration uses a relation of three primitive counts,
    # not a supplied composite formula or a lookup of the desired carry.
    fs = forms[:3]
    values = [state['A'] @ f for f in fs]
    H = ((values[0] == 3) & (values[1] >= 2)).astype(np.int64) ^ (values[2] >= 2).astype(np.int64) ^ B[:, 0]
    result['calibration'] = search(B, pack(H), fs, seconds=3)
    if result['calibration']['point'] is None:
        raise ValueError('actual embedded three-count relation calibration failed')
    atomic_json(output, result)
    result['result'] = search(B, target, forms, seconds=110)
    atomic_json(output, result)
    if result['result']['complete_iterator'] and result['result']['point'] is None:
        result['independent_replay'] = replay(B, target, result['result'])
        result['status'] = 'finite_embedded_three_count_bank_independently_excluded'
    elif result['result']['point'] is not None:
        result['status'] = 'FULL_CARE_three_count_function_NEEDS_local_QUBO_cell'
    else:
        result['status'] = 'embedded_three_count_budget_NOT_infeasibility'
    result['seconds'] = time.monotonic()-started
    atomic_json(output, result)
    print('THREE_COUNT', result['status'],
          'declared', result['result']['declared_distinct_count_triples'],
          'trades', len(result['result']['cuts']), 'point', result['result']['point'] is not None, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    run(parser.parse_args().output.resolve())

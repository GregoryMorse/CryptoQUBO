"""Independently replay completed finite one/two-count relation exclusions."""
from pathlib import Path
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.count_relation_certificate import replay
from scripts.probe_multioutput_count_top import source
from scripts.current_cell_source import EXPECTED
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound independent replay checkpoint required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) != 8
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('all eight certificate-tamper/integer-domain native controls required')
    started = time.monotonic()
    reports = {}
    for round_number in (2260, 2262):
        p = ROOT/f'research_results/compact_campaign_20261001/round{round_number}/relations.json'
        data = json.loads(p.read_bytes())
        if data['source_catalog_sha256'] != EXPECTED or data['functional_candidates'] or data['new_leaf'] is not None:
            raise ValueError('complete negative source-identical predecessor required')
        reports[round_number] = (p, data)
    result = dict(status='independent_count_relation_replay_running', source_catalog_sha256=EXPECTED,
                  cases=[], catalog_mutated=False, uniform_linear_compiler_proved=False)
    atomic_json(output, result)
    for modulus in (16384, 32768):
        current, parent, B, carry, _forms = source(modulus)
        for round_number, (p, data) in reports.items():
            case = next(c for c in data['cases'] if c['modulus'] == modulus)
            if (case['parent_fingerprint'] != inverse_leaf_fingerprint(parent)
                    or case['current_fingerprint'] != inverse_leaf_fingerprint(current)):
                raise ValueError('negative relation proof belongs to a different chart')
            stamp = time.monotonic()
            checked = replay(B, carry, case['result'])
            result['cases'].append(dict(round=round_number, modulus=modulus,
                                        source_receipt_sha256=sha(p), result=checked,
                                        seconds=time.monotonic()-stamp))
            atomic_json(output, result)
    result.update(status='ALL_declared_finite_count_relation_exclusions_independently_verified',
                  seconds=time.monotonic()-started,
                  total_count_port_combinations_covered=sum(c['result']['count_port_combinations_covered'] for c in result['cases']),
                  exact_row_trades_replayed=sum(c['result']['exact_row_trades_replayed'] for c in result['cases']))
    atomic_json(output, result)
    print('COUNT_RELATION_REPLAY', result['status'],
          'combinations', result['total_count_port_combinations_covered'],
          'trades', result['exact_row_trades_replayed'], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    run(parser.parse_args().output.resolve())

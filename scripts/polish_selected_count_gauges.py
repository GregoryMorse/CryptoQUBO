"""Do not discard a count selection before transporting all zero-word gauges."""
from pathlib import Path
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.certified_cell_gauge import best_zero_word_gauge
from scripts.current_cell_source import EXPECTED
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, compile_shared_inverse_leaf, metrics, inverse_leaf_fingerprint, shared_leaf_rank,
)


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound full zero-gauge census required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) != 3
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('all three independent typed gauge controls required')
    started = time.monotonic()
    folder = ROOT/'research_results/compact_campaign_20261001/round2276'
    selection = json.loads((folder/'selection.json').read_bytes())
    report = dict(status='selected_count_zero_gauges_running', source_catalog_sha256=EXPECTED,
        source_selection_sha256=sha(folder/'selection.json'), cases=[], useful_candidates=[],
        catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='Every exact zero-origin gauge of each selected fixed energy. '
              'Not joint gauge/count global optimality;portable proofs transported withboth decoders.')
    atomic_json(output, report)
    for case in selection['cases']:
        if not case.get('portable_full_proof_verified'):
            continue
        path = folder/f"{case['tag']}_candidate.json"
        candidate = json.loads(path.read_bytes())
        if inverse_leaf_fingerprint(candidate) != case['candidate_fingerprint']:
            raise ValueError('selection candidate changed')
        current = compile_shared_inverse_leaf(candidate['modulus'])
        polished, census = best_zero_word_gauge(candidate)
        record = dict(tag=case['tag'], raw_fingerprint=inverse_leaf_fingerprint(candidate),
            raw_metrics=metrics(candidate), polished_fingerprint=inverse_leaf_fingerprint(polished),
            polished_metrics=metrics(polished), census=census,
            incumbent_fingerprint=inverse_leaf_fingerprint(current), incumbent_metrics=metrics(current),
            all_unit_pairs=polished['verification']['unit_pairs'], portable_full_proof_verified=True)
        destination = output.parent/f"{case['tag']}_polished.json"
        atomic_json(destination, polished)
        if shared_leaf_rank(polished) < shared_leaf_rank(current):
            record['useful_candidate'] = True
            report['useful_candidates'].append(dict(tag=case['tag'], path=str(destination.relative_to(ROOT)),
                fingerprint=inverse_leaf_fingerprint(polished), variables=polished['variables'], metrics=metrics(polished)))
        report['cases'].append(record)
        atomic_json(output, report)
    report.update(status=('VERIFIED_gauged_count_gain_NEEDS_independent_admission' if report['useful_candidates'] else
                          'selected_count_zero_gauges_NO_useful_gain'), seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('SELECTED_COUNT_GAUGES', report['status'], 'useful', report['useful_candidates'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output.resolve())

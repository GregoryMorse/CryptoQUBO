"""Resolve only the16guarded conditional geometries by exact image pricing."""
from pathlib import Path
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.conditional_new_count_pair import prepare, price_image
from scripts.current_cell_source import load, EXPECTED
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound image-pricing checkpoint required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) != 5
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('allfive exhaustive/conditional/image/kernel controls required')
    state = load(32768)
    source = ROOT/'research_results/compact_campaign_20261001/round2296/pair.json'
    saved = json.loads(source.read_bytes())
    if saved['parent_fingerprint'] != inverse_leaf_fingerprint(state['parent']):
        raise ValueError('conditional source uses another actual parent')
    bank = prepare(state['B'], state['carry'], [list(f['form']) for f in state['fields']])
    unresolved = [f for f in saved['frontier']['families'] if not f['complete']]
    report = dict(status='conditional_count_images_running', source_sha256=sha(source),
        source_catalog_sha256=EXPECTED, parent_fingerprint=saved['parent_fingerprint'], cases=[],
        symbolic_range_families=[], catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='Exactfullnullspacegeometryviacount-syndromeimage. Zero-syndrome directionsKEPTforrangefitting. '
              'Onlythepreviouslyguarded16differences,notallparitydifferences.')
    atomic_json(output, report)
    started = time.monotonic()
    for old in unresolved:
        result = price_image(bank, old['difference'])
        report['cases'].append(dict(difference=old['difference'], result=result))
        report['symbolic_range_families'].extend(result.get('families', []))
        atomic_json(output, report)
    report.update(status=('conditional_image_POSITIVE_affine_families_NEED_joint_integer_ranges'
                          if report['symbolic_range_families'] else 'ALL16conditional_images_NO_six_count_geometry'),
                  seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('CONDITIONAL_IMAGES', report['status'], len(report['symbolic_range_families']),
          'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output.resolve())

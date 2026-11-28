"""Source-bound exact physical-pair enrichment of the 65536 carry obstruction."""
from pathlib import Path
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.probe_streamed_paired_span import load_source
from scripts.refreshed_count_source import EXPECTED
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from compiler.dual_guided_count_directions import physical_pair_extensions
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG


def run(output):
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG) != EXPECTED
            or sum(int(s.get('tests',0)) for s in suites) < 20
            or any(int(s.get(k,0)) for s in suites for k in ('failures','errors','skipped'))):
        raise ValueError('fresh epoch and all exact direction/range/proof controls required')
    started = time.monotonic()
    state,c,g,directions,report = load_source()
    report.update(status='dual_guided_directions_running',
        scope='Exhaustive861physicalweight2extensionsofsourceU,exactcoefficient-freeenvelopeonly;notallQUBOsorlabelability.',
        compact_quadratic_geometry=dict(width=g['n'],q=g['q'],old=g['old'],wanted=g['wanted'],forms=g['forms']))
    atomic_json(output,report)
    result = physical_pair_extensions(g['q'],g['n'],g['old'],g['wanted'],directions)
    prior = json.loads((ROOT/'research_results/compact_campaign_20261001/round2354/envelope.json').read_bytes())
    if result['source_envelope'] != prior['difference_envelope']:
        raise ValueError('freshly replayed source obstruction differs from saved epoch')
    report.update(status=result['status'],direction_enrichment=result,seconds=time.monotonic()-started,
                  catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after'] != EXPECTED:
        raise ValueError('read-only dual direction scout changed catalog')
    atomic_json(output,report)
    print('DUAL_DIRECTIONS',result['status'],'inside',len(result['inside_extensions']),
          'breaking',result['physical_pairs_breaking_original_dual'],flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())

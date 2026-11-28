"""Fresh complete-care 31-bit odd-characteristic quotient experiment."""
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
from scripts.refreshed_count_source import EXPECTED,CURRENT_FP
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from compiler.odd_count_characteristic import prepare,enumerate_classes
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG


def run(output):
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG) != EXPECTED
            or sum(int(s.get('tests',0)) for s in suites) < 5
            or any(int(s.get(k,0)) for s in suites for k in ('failures','errors','skipped'))):
        raise ValueError('fresh epoch and all quotient/native/CNF controls required')
    started = time.monotonic()
    state,c,g,directions,baseline = load_source()
    problem = prepare(g['q'],g['n'],g['old'],g['wanted'],directions)
    original = json.loads((ROOT/'research_results/compact_campaign_20261001/round2356/directions.json').read_bytes())
    if (problem['source_envelope'] != original['direction_enrichment']['source_envelope']
            or problem['quotient_variables'] != 31 or len(problem['U']) != 11 or len(c['B']) != 16384):
        raise ValueError('fresh 42-port source, 11D U, and original exact envelope must agree')
    serial = {k:problem[k] for k in ('width','U','representative_axes','quotient_variables','quotient_observables',
                                     'q','target','quotient_equations','paired_envelope_rank')}
    report = dict(status='odd_characteristic_quotient_running',source_catalog_sha256=EXPECTED,
        source_fingerprint=CURRENT_FP,source_hashes=state['source_hashes'],preparation=baseline['preparation'],
        quotient_problem=serial,catalog_mutated=False,useful_candidate=None,
        scope='OddsingletonNECESSARYgeometrymodoriginalU,ALLpairedwingsandoldselectorcostrelaxed. '
              'No integer0..3range,actualcountbudgetornewQUBOclaimed.')
    atomic_json(output,report)
    result = enumerate_classes(problem,seconds=30,maximum=64,package=ROOT/'tool_envs/cryptominisat_20261026')
    report.update(status=result['status'],characteristic_census=result,seconds=time.monotonic()-started,
                  catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after'] != EXPECTED:
        raise ValueError('read-only quotient experiment changed catalog')
    atomic_json(output,report)
    print('ODD_QUOTIENT',result['status'],'classes',len(result['classes']),
          'variables',result['quotient_variables'],'equations',result['quotient_equations'],flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())

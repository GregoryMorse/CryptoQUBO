"""Audit completeness/enrichment of the current source-bound Boolean wire bank."""
from pathlib import Path
import argparse
import sys
import time
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.current_cell_source import load, EXPECTED
from compiler.integer_count_range import prepare
from compiler.affine_boolean_bank_audit import audit
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint


def run(output, modulus):
    if output.exists():
        raise ValueError('fresh Boolean bank audit output required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 5
            or any(int(s.get(k, 0)) for s in suites for k in ('errors', 'failures', 'skipped'))):
        raise ValueError('all5 exact Boolean-bank/range controls must pass')
    started = time.monotonic(); state = load(modulus); problem = prepare(state['B'])
    result = audit(problem, [list(w['form']) for w in state['wires']], seconds=45, maximum_new=96)
    report = dict(status=result['status'], modulus=modulus, source_catalog_sha256=EXPECTED,
        parent_fingerprint=inverse_leaf_fingerprint(state['parent']),
        source_fingerprint=inverse_leaf_fingerprint(state['leaf']), source_files_sha256=state['source_hashes'],
        parent_variables=state['n'], complete_parent_rows=len(state['B']), result=result,
        catalog_mutated=False, uniform_linear_compiler_proved=False, seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('BOOLEAN_BANK_AUDIT', modulus, result['status'], 'known', result['known_classes'],
          'new', len(result['new_forms']), 'rows', len(result['encoded_height_rows']),
          'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--modulus', type=int, required=True)
    p.add_argument('--output', type=Path, required=True); a = p.parse_args(); run(a.output.resolve(), a.modulus)

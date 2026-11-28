"""Finish the sole saved triple with two exact counts and no negative third."""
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
from compiler.characteristic_odd_triple import prepare
from compiler.direct_binary_minor_mip import BinaryMinorMIP
from compiler.integer_count_range import prepare as prepare_range, verify as verify_range
from compiler.lazy_binary_minor_range import solve as lazy_solve
from compiler.current_care_technology import pack
from scripts.current_cell_source import load, EXPECTED
from scripts.probe_characteristic_odd_triple import admit_private
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint


def run(output):
    import gurobipy as gp
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG) != EXPECTED
            or sum(int(s.get('tests', 0)) for s in suites) != 3
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('fresh source and three exact direct-range controls required')
    paths = [ROOT/f'research_results/compact_campaign_20261001/round{r}/{name}.json'
             for r, name in ((2316, 'incremental'), (2318, 'reprice'))]
    saved, reprice = [json.loads(p.read_bytes()) for p in paths]
    state = load(32768)
    if any(s['source_catalog_sha256'] != EXPECTED
           or s['parent_fingerprint'] != inverse_leaf_fingerprint(state['parent']) for s in (saved, reprice)):
        raise ValueError('saved candidate chart changed')
    rows = [q for q in saved['frontier']['query_records'] if q.get('masks') == [6562288, 16801958, 90517852]]
    if len(rows) != 1:
        raise ValueError('unique saved native geometry witness required')
    row = rows[0]
    cache = {q['mask']: q['result'] for q in reprice['repriced_masks']}
    problem = prepare_range(state['B'])
    forms = []
    for mask in row['masks'][:2]:
        f = cache[mask]['form']
        if not f or not verify_range(problem, tuple(mask >> i & 1 for i in range(state['n'])), f):
            raise ValueError('the two claimed exact count forms failed original range replay')
        forms.append(f)
    mask = row['masks'][-1]
    parity = tuple(mask >> i & 1 for i in range(state['n']))
    report = dict(status='targeted_third_range_running', source_catalog_sha256=EXPECTED,
        parent_fingerprint=inverse_leaf_fingerprint(state['parent']), candidate_masks=row['masks'],
        original_geometry_sha256=sha(paths[0]), two_count_forms_verified=True,
        useful_candidate=None, attempts=[], catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='This ONE original full-care parity mask. Native negatives remain claims; independent RUP if produced.')
    atomic_json(output, report)
    started = time.monotonic()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        with BinaryMinorMIP(problem, env) as oracle:
            result = oracle.solve(parity, seconds=20)
        report['attempts'].append(dict(backend='direct_binary_minor_MIP', result=result))
        atomic_json(output, report)
        if result['form'] is None:
            result = lazy_solve(problem, parity, seconds=20)
            report['attempts'].append(dict(backend='lazy_PB_SAT_independent_RUP_if_native_UNSAT', result=result))
            atomic_json(output, report)
        if result['form'] is not None:
            forms.append(result['form'])
            g = prepare(state['B'], state['carry'], [list(f['form']) for f in state['fields']], retained=3)
            forms = [*[list(g['forms'][i]) for i in row['selected_old_indices']], *forms]
            truth = 0
            for f in forms:
                truth ^= pack((state['A'] @ np.asarray(f, dtype=np.int64))//2)
            rem, phase = g['affine'].reduce(state['carry'] ^ truth)
            if rem:
                raise ValueError('completed six-count candidate lost full original carry')
            admit_private(report, dict(count_forms=forms,
                phase=[phase >> i & 1 for i in range(state['n']+1)]), state, problem, env, output)
    report.update(status=('VERIFIED_six_count_gain_NEEDS_independent_admission' if report['useful_candidate'] else
                          'targeted_third_range_NO_gain_NOT_global_exclusion'), seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('TARGETED_THIRD', report['status'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output.resolve())

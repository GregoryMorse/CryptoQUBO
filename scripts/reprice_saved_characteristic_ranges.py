"""Reprice saved unresolved masks directly; do not mistake encoding timeout for UNSAT."""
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
from compiler.current_care_technology import pack
from compiler.count_bank_coefficient_selection import prepare as prepare_selection, solve as select
from scripts.current_cell_source import load, EXPECTED
from scripts.probe_characteristic_odd_triple import admit_private, compose
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint, metrics, shared_leaf_rank


def run(output):
    import gurobipy as gp
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG) != EXPECTED
            or sum(int(s.get('tests', 0)) for s in suites) != 3
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('fresh source pin and all three exact direct-MIP controls required')
    source = ROOT/'research_results/compact_campaign_20261001/round2316/incremental.json'
    saved = json.loads(source.read_bytes())
    state = load(32768)
    if (saved['source_catalog_sha256'] != EXPECTED
            or saved['parent_fingerprint'] != inverse_leaf_fingerprint(state['parent'])):
        raise ValueError('saved geometry belongs to another original care chart')
    g = prepare(state['B'], state['carry'], [list(f['form']) for f in state['fields']], retained=3)
    problem = prepare_range(state['B'])
    rows = [q for q in saved['frontier']['query_records'] if q['answer'] == 'SAT']
    report = dict(status='saved_range_repricing_running', source_catalog_sha256=EXPECTED,
        parent_fingerprint=inverse_leaf_fingerprint(state['parent']), saved_geometry_sha256=sha(source),
        geometry_candidates=len(rows), cache_seed_verified=0, repriced_masks=[], candidates=[],
        useful_candidate=None, catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='Same saved finite geometry points; NO new mask search. '
              'Full-care binary MIP avoids PB-to-CNF overhead. Native negatives are NOT certificates.')
    cache = {}
    for row in rows:
        for a, f in zip(row['masks'], row.get('fits', [])):
            if f['form'] is not None:
                parity = tuple(a >> i & 1 for i in range(g['n']))
                if not verify_range(problem, parity, f['form']):
                    raise ValueError('saved successful range fit did not replay in original coordinates')
                cache[a] = f
    report['cache_seed_verified'] = len(cache)
    atomic_json(output, report)
    started = time.monotonic()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        with BinaryMinorMIP(problem, env) as oracle:
            for row in rows:
                if time.monotonic()-started >= 155:
                    break
                fits = []
                for a in row['masks']:
                    if a not in cache:
                        parity = tuple(a >> i & 1 for i in range(g['n']))
                        cache[a] = oracle.solve(parity, seconds=2)
                        report['repriced_masks'].append(dict(mask=a, result=cache[a]))
                        atomic_json(output, report)
                    fits.append(cache[a])
                    if cache[a]['form'] is None:
                        break
                report['candidates'].append(dict(masks=row['masks'],
                    fitted=len([f for f in fits if f['form'] is not None])))
                if len(fits) == 3 and all(f['form'] is not None for f in fits):
                    forms = [*[list(g['forms'][i]) for i in row['selected_old_indices']],
                             *[f['form'] for f in fits]]
                    truth = 0
                    for f in forms:
                        truth ^= pack((state['A'] @ np.asarray(f, dtype=np.int64))//2)
                    rem, phase = g['affine'].reduce(g['target'] ^ truth)
                    if rem:
                        raise ValueError('saved three-count positive lost full original carry identity')
                    admit_private(report, dict(count_forms=forms,
                        phase=[phase >> i & 1 for i in range(g['n']+1)]), state, problem, env, output)
                    break
        # Individually useful new masks can combine with DIFFERENT saved masks;
        # do not throw their exact count forms away when a sibling failed.
        forms = [*[list(f['form']) for f in state['fields']],
                 *[f['form'] for f in cache.values() if f['form'] is not None]]
        try:
            selection_problem = prepare_selection(state['B'], state['carry'], forms, state['parent']['coefficients'])
        except ValueError as error:
            report['pooled_bank_guard'] = str(error)
        else:
            if selection_problem['status'] == 'prepared_exact_minimum_count_selection':
                report['pooled_bank_minimum_states'] = selection_problem['minimum_count_states']
                result = select(selection_problem, env, seconds=15)
                report['pooled_bank_selection'] = result
                s = result['point']
                child, census = compose(state['parent'], s['forms'], s['phase'])
                path = output.parent/'pooled_count_candidate.json'
                atomic_json(path, child)
                report['pooled_candidate'] = dict(path=str(path.relative_to(ROOT)), variables=child['variables'],
                    fingerprint=inverse_leaf_fingerprint(child), metrics=metrics(child), gauge_census=census)
                if shared_leaf_rank(child) < shared_leaf_rank(state['leaf']):
                    report['useful_candidate'] = dict(report['pooled_candidate'], independent_admission_STILL_required=True)
    report.update(status=('VERIFIED_direct_range_gain_NEEDS_independent_admission' if report['useful_candidate'] else
                          'saved_geometry_repriced_NO_gain_NOT_global_exclusion'), seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('DIRECT_RANGE_REPRICE', report['status'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output.resolve())

"""Select across all individually verified range discoveries, not just their original triples."""
from pathlib import Path
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.integer_count_range import prepare as prepare_range, verify as verify_range
from compiler.count_bank_coefficient_selection import prepare, solve
from scripts.current_cell_source import load, EXPECTED
from scripts.probe_characteristic_odd_triple import compose
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint, metrics, shared_leaf_rank


def run(output):
    import gurobipy as gp
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG) != EXPECTED
            or sum(int(s.get('tests', 0)) for s in suites) != 12
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('fresh source and all 12 exact/exhaustive/coefficient-selection controls required')
    paths = [ROOT/f'research_results/compact_campaign_20261001/round{r}/{name}.json'
             for r, name in ((2316, 'incremental'), (2318, 'reprice'))]
    saved, reprice = [json.loads(p.read_bytes()) for p in paths]
    state = load(32768)
    if any(s['source_catalog_sha256'] != EXPECTED
           or s['parent_fingerprint'] != inverse_leaf_fingerprint(state['parent']) for s in (saved, reprice)):
        raise ValueError('saved individual formulas belong to another parent')
    problem = prepare_range(state['B'])
    forms = {tuple(f['form']) for f in state['fields']}
    old_count = len(forms)
    positives = []
    for row in saved['frontier']['query_records']:
        positives.extend((mask, result) for mask, result in zip(row.get('masks', []), row.get('fits', []))
                         if result['form'] is not None)
    positives.extend((row['mask'], row['result']) for row in reprice['repriced_masks']
                     if row['result']['form'] is not None)
    for mask, result in positives:
        f = result['form']
        parity = tuple(mask >> i & 1 for i in range(state['n']))
        if not verify_range(problem, parity, f):
            raise ValueError('pooled count failed original integer range/parity check')
        forms.add(min(tuple(f), (3-f[0], *[-v for v in f[1:]])))
    report = dict(status='pooled_range_selection_running', source_catalog_sha256=EXPECTED,
        parent_fingerprint=inverse_leaf_fingerprint(state['parent']), source_files_sha256={str(p.relative_to(ROOT)):sha(p) for p in paths},
        original_count_forms=old_count, pooled_count_forms=len(forms), positive_records_replayed=len(positives),
        useful_candidate=None, catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='Only pooled exact integer count formulas from saved 2316/2318. '
              'Minimum count cover via exact BFS or weight4+4 meet-in-middle; not all possible counts or QUBOs.')
    atomic_json(output, report)
    started = time.monotonic()
    selection = prepare(state['B'], state['carry'], [list(f) for f in sorted(forms)], state['parent']['coefficients'])
    report.update(rank=selection['rank'], minimum_count_states=selection['minimum_count_states'],
                  minimum_count_method=selection['minimum_count_method'])
    atomic_json(output, report)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        result = solve(selection, env, seconds=35)
    report['coefficient_selection'] = result
    p = result['point']
    child, census = compose(state['parent'], p['forms'], p['phase'])
    path = output.parent/'pooled_candidate.json'
    atomic_json(path, child)
    report['candidate'] = dict(path=str(path.relative_to(ROOT)), variables=child['variables'],
        fingerprint=inverse_leaf_fingerprint(child), metrics=metrics(child), gauge_census=census,
        public_typed_certificate_verified=True)
    if shared_leaf_rank(child) < shared_leaf_rank(state['leaf']):
        report['useful_candidate'] = dict(report['candidate'], independent_admission_STILL_required=True)
    report.update(status=('VERIFIED_pooled_range_gain_NEEDS_independent_admission' if report['useful_candidate'] else
                          'pooled_range_bank_NO_gain_NOT_global_exclusion'), seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('POOLED_RANGE', report['status'], report['minimum_count_states'], report['candidate']['metrics'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output.resolve())

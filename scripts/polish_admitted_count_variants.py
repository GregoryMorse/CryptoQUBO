"""Enumerate a few equivalent new-count formulas, then optimize the assembled leaf."""
from pathlib import Path
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.admitted_count_source import load, EXPECTED
from scripts.compose_count_discovery import materialize
from compiler.count_parity_variant_pool import canonical, enumerate_variants
from compiler.count_bank_coefficient_selection import prepare, solve
from compiler.integer_count_range import prepare as prepare_range
from scripts.probe_characteristic_odd_triple import odd_mask
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint, shared_leaf_rank, metrics


def run(output):
    import gurobipy as gp
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG) != EXPECTED
            or sum(int(s.get('tests', 0)) for s in suites) != 4
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('fresh source and all4licensed exact variant/selection controls required')
    state = load()
    base = ROOT/'research_results/compact_campaign_20261001'
    old = json.loads((base/'round2138/recovered32768.json').read_bytes())
    old_forms = {canonical(f['form']) for f in old['count_bank']}
    novel = [f for f in state['payload']['forms'] if canonical(f) not in old_forms]
    if len(novel) != 3:
        raise ValueError('the three newly admitted parity classes changed')
    pool = [list(f['form']) for f in state['fields']]
    problem = prepare_range(state['B'])
    report = dict(status='new_count_variant_enumeration_running', source_catalog_sha256=EXPECTED,
        source_fingerprint=inverse_leaf_fingerprint(state['leaf']), parent_fingerprint=inverse_leaf_fingerprint(state['parent']),
        variants=[], useful_candidate=None, catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='Same coefficient-parity classes; count high bits agree modulo old affine phase. '
              'Variants change ENERGY coefficients and are NOT discarded as redundant. '
              'Enumeration no-goods are local and NOT feasibility cuts. Max7newforms per3newclasses gives<=127forms.')
    atomic_json(output, report)
    started = time.monotonic()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        for f in novel:
            parity = tuple(v & 1 for v in f[1:])
            result = enumerate_variants(problem, parity, f, env, seconds=18, maximum_new=7, known=pool)
            pool.extend(result['forms'])
            report['variants'].append(dict(mask=odd_mask(f), result=result))
            atomic_json(output, report)
        selection = prepare(state['B'], state['carry'], pool, state['parent']['coefficients'])
        report.update(pooled_forms=len(selection['forms']), syndrome_rank=selection['rank'],
                      minimum_count_states=selection['minimum_count_states'])
        result = solve(selection, env, seconds=30)
    report['coefficient_selection'] = result
    p = result['point']
    candidate, census = materialize(state['parent'], p['forms'], p['phase'])
    path = output.parent/'candidate.json'
    atomic_json(path, candidate)
    report['candidate'] = dict(path=path.relative_to(ROOT).as_posix(), variables=candidate['variables'],
        metrics=metrics(candidate), fingerprint=inverse_leaf_fingerprint(candidate), gauge_census=census)
    if shared_leaf_rank(candidate) < shared_leaf_rank(state['leaf']):
        report['useful_candidate'] = dict(report['candidate'], independent_admission_STILL_required=True)
    report.update(status=('VERIFIED_count_variant_gain_NEEDS_independent_admission' if report['useful_candidate'] else
                          'finite_count_variant_polish_NO_gain'), seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('COUNT_VARIANT_POLISH', report['status'], report['candidate']['metrics'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output.resolve())

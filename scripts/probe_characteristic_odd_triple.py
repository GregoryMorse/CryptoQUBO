"""Price one EVEN direction;search an unrestricted odd characteristic.

Original count variants are phase-quotiented ONLY for feasibility. They
are restored to the coefficient selector immediately on a useful point.
All conditional controls explicitly disclose their supplied direction.
"""
from pathlib import Path
from itertools import combinations
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.characteristic_odd_triple import prepare, solve
from compiler.one_new_count_geometry import solve as global_solve
from compiler.integer_count_range import prepare as prepare_range
from compiler.current_care_technology import pack
from compiler.count_bank_coefficient_selection import prepare as prepare_selection, solve as select
from compiler.general_count_dyadic_lift import construct, attach, verify
from compiler.certified_cell_gauge import zero_word_gauge_choice, gauged_lift
from scripts.current_cell_source import load, EXPECTED
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, inverse_leaf_fingerprint, metrics, shared_leaf_rank, verify_shared_leaf_certificate,
)


def odd_mask(f):
    return sum((a & 1) << i for i, a in enumerate(f[1:]))


def teacher_target(B, A, forms):
    high = [(A @ np.asarray(f, dtype=np.int64))//2 for f in forms]
    return pack(np.bitwise_xor.reduce(np.asarray(high), axis=0) ^ B[:, 0]^B[:, -1])


def directions(state):
    n = state['n']
    current = sorted({odd_mask(f) for f in state['payload']['forms']})
    known = sorted({odd_mask(f['form']) for f in state['fields']})
    seen = set()
    for source in ('current_pair', 'coordinate_pair', 'known_pair', 'known_single_flip'):
        values = ((a ^ b for a, b in combinations(current, 2)) if source == 'current_pair' else
                  ((1 << i) | (1 << j) for i, j in combinations(range(n), 2)) if source == 'coordinate_pair' else
                  (a ^ b for a, b in combinations(known, 2)) if source == 'known_pair' else
                  (a ^ (1 << i) for a in known for i in range(n)))
        for u in values:
            if u and not u.bit_count() % 2 and u not in seen:
                seen.add(u)
                yield u, source


def compose(parent, forms, phase):
    raw = attach(parent, construct(parent, forms, phase))
    proof = verify(parent, raw)
    gauge, census = zero_word_gauge_choice(raw, proof['all_zero_words'])
    child = gauged_lift(raw, gauge)
    child['verification'] = verify_shared_leaf_certificate(child)
    return child, census


def admit_private(report, p, state, problem, env, output):
    parent, current = state['parent'], state['leaf']
    atomic_json(output.parent/'full_care_frontier_point.json', p)
    raw, raw_gauge = compose(parent, p['count_forms'], p['phase'])
    raw_path = output.parent/'raw_geometry_candidate.json'
    atomic_json(raw_path, raw)
    report['raw_public_candidate'] = dict(path=str(raw_path.relative_to(ROOT)), variables=raw['variables'],
        fingerprint=inverse_leaf_fingerprint(raw), metrics=metrics(raw), gauge_census=raw_gauge)
    report['status'] = 'NEW_frontier_point_publicly_verified_coefficient_variants_restoring'
    atomic_json(output, report)
    # All fields,not just the geometry representatives. New count outputs
    # are the LAST THREE in both supported discovery representations.
    pool = [*[list(f['form']) for f in state['fields']], *p['count_forms'][-3:]]
    selection_problem = prepare_selection(state['B'], state['carry'], pool, parent['coefficients'])
    selection = select(selection_problem, env, seconds=25)
    s = selection['point']
    polished, census = compose(parent, s['forms'], s['phase'])
    polished_path = output.parent/'coefficient_selected_candidate.json'
    atomic_json(polished_path, polished)
    report['coefficient_selection'] = selection
    report['selected_public_candidate'] = dict(path=str(polished_path.relative_to(ROOT)),
        variables=polished['variables'], fingerprint=inverse_leaf_fingerprint(polished),
        metrics=metrics(polished), gauge_census=census)
    best, path = min(((raw, raw_path), (polished, polished_path)), key=lambda q: shared_leaf_rank(q[0]))
    if shared_leaf_rank(best) < shared_leaf_rank(current):
        report['useful_candidate'] = dict(path=str(path.relative_to(ROOT)), variables=best['variables'],
            fingerprint=inverse_leaf_fingerprint(best), metrics=metrics(best),
            public_typed_arithmetic_proof_verified=True, independent_admission_STILL_required=True)


def run(output):
    import gurobipy as gp
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound characteristic-triple pilot required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) != 6
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('allsix identity/direction/fullnative/range/classquotient/controller controls required')
    started = time.monotonic()
    state = load(32768)
    B, A = state['B'], state['A']
    problem = prepare_range(B)
    package = ROOT/'tool_envs/cryptominisat_20261026'
    report = dict(status='characteristic_triple_conditional_teachers_running', source_catalog_sha256=EXPECTED,
        parent_fingerprint=inverse_leaf_fingerprint(state['parent']), source_files_sha256=state['source_hashes'],
        calibrations=[], quotient_global_probe=None, conditional_queries=[], useful_candidate=None,
        catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='FixONLYevenu;searchALLodds/EVENv,all3actualrootmasksinteger-fitted. '
              'ugrammarfiniteanddeclared. OldsyndromeclassesmergedONLYforat-mostfeasibility;'
              'allcoefficientvariantsrestoredonpoint. Conditionalteacherssupplyureference,NOTunconditionedprediction.')
    atomic_json(output, report)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        for axes in ((0, 1, 2, 3, 4, 5), (1, 2, 3, 4, 5, 6)):
            forms = [state['payload']['forms'][i] for i in axes]
            H = teacher_target(B, A, forms)
            g = prepare(B, H, forms[:3], retained=3, at_most=False, collapse_old=False)
            u = odd_mask(forms[3]) ^ odd_mask(forms[5])
            result = solve(g, problem, u, package, env, seconds=12, range_seconds=1.2)
            report['calibrations'].append(dict(teacher_indices=list(axes),
                reference_even_direction_SUPPLIED=True, reference_count_forms_NOT_seeded=True, result=result))
            atomic_json(output, report)
        if not all(c['result']['point'] for c in report['calibrations']):
            report.update(status='conditional_characteristic_teacher_unresolved_FRONTIER_SKIPPED',
                          seconds=time.monotonic()-started)
            atomic_json(output, report)
            print('CHARACTERISTIC_TRIPLE', report['status'], flush=True)
            return
        g = prepare(B, state['carry'], [list(f['form']) for f in state['fields']], retained=3)
        report['old_class_quotient'] = g['old_class_quotient']
        atomic_json(output, report)
        baseline = global_solve(problem, B, state['carry'], [list(f) for f in g['forms']], env,
            retained=3, at_most=True, new_outputs=3, mask_mode='odd', seconds=20,
            backend='native_xor', native_package=package, flatten_native_equations=True)
        report['quotient_global_probe'] = baseline
        atomic_json(output, report)
        if baseline['point']:
            admit_private(report, baseline['point'], state, problem, env, output)
        else:
            grammar = list(directions(state))
            report['declared_directions'] = len(grammar)
            report['direction_grammar_complete'] = False
            report['status'] = 'conditional_characteristic_frontier_running'
            atomic_json(output, report)
            cache = {}
            search_started = time.monotonic()
            for u, origin in grammar:
                remaining = 90-(time.monotonic()-search_started)
                if remaining < .1:
                    break
                result = solve(g, problem, u, package, env, seconds=min(4, remaining),
                    range_seconds=.8, range_cache=cache)
                report['conditional_queries'].append(dict(direction=u, origin=origin, result=result))
                atomic_json(output, report)
                if result['point']:
                    admit_private(report, result['point'], state, problem, env, output)
                    break
            else:
                report['direction_grammar_complete'] = True
            report['conditional_seconds'] = time.monotonic()-search_started
    report.update(status=('VERIFIED_characteristic_triple_gain_NEEDS_independent_admission' if report['useful_candidate'] else
                          'characteristic_triple_NO_gain_IN_budget_NOT_global_exclusion'), seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('CHARACTERISTIC_TRIPLE', report['status'], report['useful_candidate'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output.resolve())

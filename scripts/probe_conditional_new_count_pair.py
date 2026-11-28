"""Two-new-count conditional compiler with all zero-selector directions kept."""
from pathlib import Path
import argparse
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.conditional_new_count_pair import solve
from compiler.integer_count_range import prepare
from compiler.current_care_technology import pack
from compiler.general_count_dyadic_lift import construct, attach, verify
from compiler.certified_cell_gauge import zero_word_gauge_choice, gauged_lift
from scripts.current_cell_source import load, EXPECTED
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, inverse_leaf_fingerprint, metrics, shared_leaf_rank, verify_shared_leaf_certificate,
)


def run(output):
    import gurobipy as gp
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound conditional two-new-count pilot required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) != 6
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('all six conditional/full-nullspace/range/signature controls required')
    started = time.monotonic()
    state = load(32768)
    B, A = state['B'], state['A']
    parent, current = state['parent'], state['leaf']
    problem = prepare(B)
    report = dict(status='conditional_two_new_count_controls_running', source_catalog_sha256=EXPECTED,
        parent_fingerprint=inverse_leaf_fingerprint(parent), source_files_sha256=state['source_hashes'],
        calibrations=[], frontier=None, useful_candidate=None, catalog_mutated=False,
        uniform_linear_compiler_proved=False,
        scope='Conditiond=aXORb,solvecompletea-nullspace andexactminimumretained-countBFS. '
              'Onlydgrammarisrestricted. Zeroselector directionsNOTdiscarded. Rangefits stillrequired. '
              'Conditionalteachers explicitlysupplyd,NOTclaimedunconditioneddiscovery.')
    atomic_json(output, report)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        for axes in ((0, 1, 2, 3, 4), (2, 3, 4, 5, 6)):
            forms = [state['payload']['forms'][i] for i in axes]
            high = [(A @ np.asarray(f, dtype=np.int64))//2 for f in forms]
            H = np.bitwise_xor.reduce(np.asarray(high), axis=0) ^ B[:, 0] ^ B[:, -1]
            difference = sum(((forms[3][i+1]^forms[4][i+1])&1) << i for i in range(B.shape[1]))
            result = solve(problem, B, pack(H), forms[:3], env, seconds=12, differences=[difference])
            report['calibrations'].append(dict(teacher_current_count_indices=list(axes),
                conditional_difference_supplied_from_reference=True,
                new_count_forms_NOT_seeded=True, result=result))
            atomic_json(output, report)
        if not all(c['result']['point'] for c in report['calibrations']):
            report.update(status='actual_conditional_teacher_unresolved_FRONTIER_SKIPPED', seconds=time.monotonic()-started)
            atomic_json(output, report)
            print('TWO_NEW_COUNT', report['status'], flush=True)
            return
        result = solve(problem, B, state['carry'], [list(f['form']) for f in state['fields']], env, seconds=110)
        report['frontier'] = result
        atomic_json(output, report)
        if result['point']:
            p = result['point']
            raw = attach(parent, construct(parent, p['count_forms'], p['phase']))
            proof = verify(parent, raw)
            gauge, census = zero_word_gauge_choice(raw, proof['all_zero_words'])
            child = gauged_lift(raw, gauge)
            child['verification'] = verify_shared_leaf_certificate(child)
            path = output.parent/'candidate.json'
            atomic_json(path, child)
            report.update(candidate_path=str(path.relative_to(ROOT)), candidate_fingerprint=inverse_leaf_fingerprint(child),
                candidate_variables=child['variables'], candidate_metrics=metrics(child), gauge_census=census,
                public_typed_arithmetic_proof_verified=True)
            if shared_leaf_rank(child) < shared_leaf_rank(current):
                report['useful_candidate'] = dict(path=report['candidate_path'], variables=child['variables'], metrics=metrics(child))
    report.update(status=('VERIFIED_TWO_NEW_count_lift_NEEDS_independent_admission' if report['useful_candidate'] else
                          'conditional_two_new_count_frontier_unresolved_NOT_excluded'), seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('TWO_NEW_COUNT', report['status'], report['useful_candidate'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output.resolve())

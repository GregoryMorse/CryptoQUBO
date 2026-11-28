"""Separate the exact odd/even norm branches of three-new-count synthesis."""
from pathlib import Path
import argparse
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.one_new_count_geometry import solve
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
        raise ValueError('fresh source-bound complement split required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) != 11
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('all eleven native/CNF/complementtaxonomy controls required')
    started = time.monotonic()
    state = load(32768)
    B, A = state['B'], state['A']
    parent, current = state['parent'], state['leaf']
    problem = prepare(B)
    extra = dict(backend='native_xor', native_package=ROOT/'tool_envs/cryptominisat_20261026',
                 flatten_native_equations=True, new_outputs=3)
    report = dict(status='complement_split_teachers_running', source_catalog_sha256=EXPECTED,
        parent_fingerprint=inverse_leaf_fingerprint(parent), source_files_sha256=state['source_hashes'],
        calibrations=[], frontier=[], useful_candidate=None, catalog_mutated=False,
        uniform_linear_compiler_proved=False,
        scope='Actualcomplementclosedfullaffinerankchart;oldmasknormsodd,targetcomplementdeltaconstant. '
              'ThreeDISTINCTNONZEROnewmasks:alloddORallevenwithXORzero. Zeromasksdominatedbyfewercounts. '
              'Separatebranches,andbranch-specificteacheradmission. NotallQUBOarchitectures.')
    atomic_json(output, report)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        for axes in ((0, 1, 2, 3, 4, 5), (1, 2, 3, 4, 5, 6)):
            forms = [state['payload']['forms'][i] for i in axes]
            high = [(A @ np.asarray(f, dtype=np.int64))//2 for f in forms]
            H = np.bitwise_xor.reduce(np.asarray(high), axis=0) ^ B[:, 0] ^ B[:, -1]
            result = solve(problem, B, pack(H), forms[:3], env, retained=3, seconds=20,
                           mask_mode='odd', **extra)
            report['calibrations'].append(dict(branch='odd', reference_forms_NOT_seeded=True, result=result))
            atomic_json(output, report)
        forms = state['payload']['forms'][:3]
        H = ((B[:, 0]&B[:, 1])^(B[:, 0]&B[:, 2])^(B[:, 1]&B[:, 2]))
        for f in forms:
            H ^= (A @ np.asarray(f, dtype=np.int64))//2
        H ^= B[:, 0]^B[:, -1]
        result = solve(problem, B, pack(H), forms, env, retained=3, seconds=20,
                       mask_mode='even_zero_sum', **extra)
        report['calibrations'].append(dict(branch='even_zero_sum',
            teacher='MAJofthreeoldphysicalportsXORthreeoldcount-highsXORoldphase',
            reference_forms_NOT_seeded=True, reference_difference_NOT_supplied=True, result=result))
        atomic_json(output, report)
        for branch in ('odd', 'even_zero_sum'):
            controls = [c for c in report['calibrations'] if c['branch'] == branch]
            if not all(c['result']['point'] for c in controls):
                report['frontier'].append(dict(branch=branch, skipped_due_to_teacher=True))
                continue
            result = solve(problem, B, state['carry'], [list(f['form']) for f in state['fields']], env,
                retained=3, at_most=True, seconds=30, mask_mode=branch, **extra)
            report['frontier'].append(dict(branch=branch, result=result))
            atomic_json(output, report)
            if result['point'] is None:
                continue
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
                break
    report.update(status=('VERIFIED_complement_split_gain_NEEDS_independent_admission' if report['useful_candidate'] else
                          'complement_split_NO_gain_IN_budget_NOT_global_exclusion'), seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('COMPLEMENT_SPLIT', report['status'], report['useful_candidate'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output.resolve())

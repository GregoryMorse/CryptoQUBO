"""Persistent all-direction master; assumptions guide but never narrow its scope."""
from pathlib import Path
import argparse
import sys
import time
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.characteristic_odd_triple import prepare
from compiler.incremental_characteristic_master import search
from compiler.integer_count_range import prepare as prepare_range
from scripts.current_cell_source import load, EXPECTED
from scripts.probe_characteristic_odd_triple import odd_mask, teacher_target, directions, admit_private
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint


def run(output):
    import gurobipy as gp
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-pinned incremental experiment required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) != 8
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('all eight native/identity/full-care controls must pass without skips')
    started = time.monotonic()
    state = load(32768)
    B, A = state['B'], state['A']
    problem = prepare_range(B)
    package = ROOT/'tool_envs/cryptominisat_20261026'
    report = dict(status='conditional_teachers_running', source_catalog_sha256=EXPECTED,
        parent_fingerprint=inverse_leaf_fingerprint(state['parent']), source_files_sha256=state['source_hashes'],
        calibrations=[], useful_candidate=None, catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='ALL odd characteristic and even directions symbolic in ONE solver. '
              'Temporary assumption cubes do NOT permanently restrict the master. '
              'Conditional teachers supply the extreme-pair direction, NOT count forms. '
              'Old-class normalization ONLY for feasibility; restore coefficient variants on any point.')
    atomic_json(output, report)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        for axes in ((0, 1, 2, 3, 4, 5), (1, 2, 3, 4, 5, 6)):
            forms = [state['payload']['forms'][i] for i in axes]
            g = prepare(B, teacher_target(B, A, forms), forms[:3], retained=3,
                        at_most=False, collapse_old=False)
            masks = sorted(odd_mask(f) for f in forms[3:])
            result = search(g, problem, package, env, seconds=12,
                            forced_direction=masks[0]^masks[-1], range_seconds=1.2)
            report['calibrations'].append(dict(teacher_indices=list(axes), result=result,
                reference_even_direction_SUPPLIED=True, reference_count_forms_NOT_seeded=True))
            atomic_json(output, report)
        if not all(c['result']['point'] for c in report['calibrations']):
            report.update(status='conditional_teacher_unresolved_FRONTIER_SKIPPED', seconds=time.monotonic()-started)
            atomic_json(output, report)
            return
        g = prepare(B, state['carry'], [list(f['form']) for f in state['fields']], retained=3)
        grammar = list(directions(state))
        report.update(status='persistent_all_direction_search_running',
                      old_class_quotient=g['old_class_quotient'], declared_cube_directions=len(grammar))
        atomic_json(output, report)
        result = search(g, problem, package, env, seconds=110, directions=grammar, range_seconds=1.2)
        report['frontier'] = result
        atomic_json(output, report)
        if result['point']:
            admit_private(report, result['point'], state, problem, env, output)
    report.update(status=('VERIFIED_incremental_gain_NEEDS_independent_admission' if report['useful_candidate'] else
                          'incremental_NO_modular_gain_IN_budget_NOT_global_exclusion'), seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('INCREMENTAL_CHARACTERISTIC', report['status'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output.resolve())

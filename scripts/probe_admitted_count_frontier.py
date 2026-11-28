"""One/two/three unknown count outputs against the admitted106-form source epoch."""
from pathlib import Path
import argparse
import sys
import time
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.admitted_count_source import load, EXPECTED, count_fields
from scripts.probe_characteristic_odd_triple import odd_mask, teacher_target
from scripts.compose_count_discovery import admit_private
from compiler.characteristic_odd_triple import prepare
from compiler.one_new_count_geometry import solve as global_solve
from compiler.incremental_characteristic_master import search
from compiler.symbolic_count_range_oracle import SymbolicCountRangeOracle
from compiler.integer_count_range import prepare as prepare_range
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint


def enrich(state, records, report):
    fresh = [r['form'] for r in records if r.get('form') is not None]
    if not fresh:
        return
    try:
        fields = count_fields(state['B'], [*[list(f['form']) for f in state['fields']], *fresh], state['payload']['forms'])
    except ValueError as error:
        if 'bounded count bank' not in str(error):
            raise
        report['enrichment_128_form_guard_reached'] = True
        return
    state['fields'] = fields


def run(output):
    import gurobipy as gp
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG) != EXPECTED
            or sum(int(s.get('tests', 0)) for s in suites) != 12
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('fresh admitted source and all12exact/native/integrated controls required')
    started = time.monotonic()
    state = load()
    problem = prepare_range(state['B'])
    package = ROOT/'tool_envs/cryptominisat_20261026'
    report = dict(status='admitted_count_range_controls_running', source_catalog_sha256=EXPECTED,
        source_fingerprint=inverse_leaf_fingerprint(state['leaf']), parent_fingerprint=inverse_leaf_fingerprint(state['parent']),
        source_files_sha256=state['source_hashes'], original_count_forms=len(state['fields']),
        physical_parent_variables=state['n'], complete_parent_rows=len(state['B']), current_count_states=len(state['old']),
        parent_bound_Boolean_readouts=len(state['wires']), range_controls=[], teacher=None, cases=[],
        useful_candidate=None, catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='New42leaf/SAMEactual35parent;old103formsplus3admittedforms,allfull-care-replayed. '
              '<=5parallelcountoutputs target41variables. Old103-bank exclusions NOT transferred. '
              'Range cores shrink only on UNSAT weaker assumptions; novel RUP steps always checked. '
              'All counts/outputs charged; no binary/range adapters or hardware claims.')
    atomic_json(output, report)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        with SymbolicCountRangeOracle(problem) as oracle:
            for index in (0, 3, 5):
                mask = odd_mask(state['payload']['forms'][index])
                result = oracle.solve(tuple(mask >> i & 1 for i in range(state['n'])), seconds=5, proof_seconds=.5)
                report['range_controls'].append(dict(current_count_index=index, result=result, reference_form_NOT_seeded=True))
                atomic_json(output, report)
            if not all(c['result']['form'] is not None for c in report['range_controls']):
                report.update(status='admitted_actual_range_controls_unresolved_FRONTIER_SKIPPED', seconds=time.monotonic()-started)
                atomic_json(output, report)
                return
            enrich(state, [c['result'] for c in report['range_controls']], report)
            forms = state['payload']['forms'][:5]
            teacher = global_solve(problem, state['B'], teacher_target(state['B'], state['A'], forms), forms[:4],
                retained=4, new_outputs=1, seconds=8, range_seconds=2, backend='native_xor', native_package=package,
                flatten_native_equations=True, mask_mode='odd', range_oracle=oracle)
            report['teacher'] = teacher
            atomic_json(output, report)
            if teacher['point'] is None:
                report.update(status='admitted_cold_one_count_teacher_unresolved_FRONTIER_SKIPPED', seconds=time.monotonic()-started)
                atomic_json(output, report)
                return
            enrich(state, teacher['individually_verified_count_forms'], report)
            report['status'] = 'admitted_five_count_frontier_running'
            for new, retained, mode, budget in ((1, 4, 'odd', 10), (2, 3, 'odd', 20),
                                                (3, 2, 'characteristic_odd', 80), (3, 2, 'even_zero_sum', 16)):
                g = prepare(state['B'], state['carry'], [list(f['form']) for f in state['fields']], retained=retained)
                record = dict(new_outputs=new, retained_limit=retained, mode=mode,
                              count_forms=len(state['fields']), count_classes=len(g['forms']))
                if mode == 'characteristic_odd':
                    result = search(g, problem, package, env, seconds=budget, range_seconds=3, range_oracle=oracle)
                else:
                    result = global_solve(problem, state['B'], state['carry'], [list(f) for f in g['forms']], env,
                        retained=retained, new_outputs=new, at_most=True, mask_mode=mode, seconds=budget, range_seconds=3,
                        backend='native_xor', native_package=package, flatten_native_equations=True, range_oracle=oracle)
                record['result'] = result
                report['cases'].append(record)
                atomic_json(output, report)
                p = result['point']
                if p:
                    new_forms = p.get('new_count_forms', p['count_forms'][-new:])
                    admit_private(report, p, new_forms, state, env, output)
                    break
                enrich(state, result.get('individually_verified_count_forms', []), report)
                atomic_json(output, report)
    report.update(status=('VERIFIED_admitted_count_gain_NEEDS_independent_admission' if report['useful_candidate'] else
                          'admitted_five_count_frontier_NO_gain_IN_budget_NOT_global_exclusion'),
                  final_count_forms=len(state['fields']), seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('ADMITTED_COUNT_FRONTIER', report['status'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output.resolve())

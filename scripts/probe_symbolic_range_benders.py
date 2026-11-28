"""Validate persistent range cores, then let them prune the same full geometry master."""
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
from compiler.symbolic_count_range_oracle import SymbolicCountRangeOracle
from compiler.integer_count_range import prepare as prepare_range
from scripts.current_cell_source import load, EXPECTED
from scripts.probe_characteristic_odd_triple import odd_mask, admit_private
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint


def run(output):
    import gurobipy as gp
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG) != EXPECTED
            or sum(int(s.get('tests', 0)) for s in suites) != 6
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('fresh source and six exact symbolic/native characteristic controls required')
    started = time.monotonic()
    state = load(32768)
    problem = prepare_range(state['B'])
    report = dict(status='symbolic_range_actual_controls_running', source_catalog_sha256=EXPECTED,
        parent_fingerprint=inverse_leaf_fingerprint(state['parent']), controls=[], frontier=None,
        useful_candidate=None, catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='Same actual parent; persistent symbolic integer range model. '
              'Assumption cores give reusable necessary mask clauses in ALL three count roles. '
              'Native cores are NOT independent proofs unless fresh CNF/RUP replay succeeds. '
              'Unknown range masks remain heuristic skips, NOT infeasibility.')
    atomic_json(output, report)
    with SymbolicCountRangeOracle(problem) as oracle:
        for index in (0, 3, 6):
            mask = odd_mask(state['payload']['forms'][index])
            r = oracle.solve(tuple(mask >> i & 1 for i in range(state['n'])), seconds=5, proof_seconds=.5)
            report['controls'].append(dict(current_count_index=index, mask=mask, result=r,
                                           reference_count_form_NOT_seeded=True))
            atomic_json(output, report)
        if not all(c['result']['form'] is not None for c in report['controls']):
            report.update(status='symbolic_actual_range_control_unresolved_FRONTIER_SKIPPED', seconds=time.monotonic()-started)
            atomic_json(output, report)
            return
        g = prepare(state['B'], state['carry'], [list(f['form']) for f in state['fields']], retained=3)
        report.update(status='symbolic_range_Benders_frontier_running', old_class_quotient=g['old_class_quotient'])
        atomic_json(output, report)
        result = search(g, problem, ROOT/'tool_envs/cryptominisat_20261026', seconds=110,
                        range_seconds=4, range_oracle=oracle)
        report['frontier'] = result
        atomic_json(output, report)
        if result['point']:
            with gp.Env(empty=True) as env:
                env.setParam('OutputFlag', 0)
                env.setParam('ThreadLimit', 1)
                env.start()
                admit_private(report, result['point'], state, problem, env, output)
    report.update(status=('VERIFIED_symbolic_range_Benders_gain_NEEDS_independent_admission' if report['useful_candidate'] else
                          'symbolic_range_Benders_NO_gain_IN_budget_NOT_global_exclusion'), seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('SYMBOLIC_RANGE_BENDERS', report['status'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output.resolve())

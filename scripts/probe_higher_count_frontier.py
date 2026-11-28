"""Four/five genuinely unknown counts, including unrestricted norm mixtures."""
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
from scripts.admitted_count_source import load, EXPECTED, count_fields
from scripts.probe_characteristic_odd_triple import odd_mask
from scripts.compose_count_discovery import admit_private
from compiler.characteristic_odd_triple import prepare
from compiler.one_new_count_geometry import solve
from compiler.symbolic_count_range_oracle import SymbolicCountRangeOracle
from compiler.integer_count_range import prepare as prepare_range
from compiler.count_readout_decomposition import three_readout_decompositions
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint


def run(output):
    import gurobipy as gp
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG) != EXPECTED
            or sum(int(s.get('tests', 0)) for s in suites) != 11
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('fresh higher-count source and all11exact/native/decomposition controls required')
    started = time.monotonic()
    state = load()
    source = ROOT/'research_results/compact_campaign_20261001/round2332/frontier.json'
    previous = json.loads(source.read_bytes())
    if previous['source_fingerprint'] != inverse_leaf_fingerprint(state['leaf']):
        raise ValueError('prior same-parent source changed')
    extras = [c['result']['form'] for c in previous['range_controls']]
    extras.extend(c['form'] for c in previous['teacher']['individually_verified_count_forms'])
    state['fields'] = count_fields(state['B'], [*[list(f['form']) for f in state['fields']], *extras], state['payload']['forms'])
    report = dict(status='higher_count_structure_analysis_running', source_catalog_sha256=EXPECTED,
        source_fingerprint=inverse_leaf_fingerprint(state['leaf']), parent_fingerprint=inverse_leaf_fingerprint(state['parent']),
        source_files_sha256=dict(state['source_hashes'], **{str(source.relative_to(ROOT)):sha(source)}),
        count_forms=len(state['fields']), Boolean_readouts=len(state['wires']), decomposition=None,
        range_controls=[], cases=[], useful_candidate=None, catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='SAME35parent,<=5countoutputs. FourNEW+<=1bankcount and fiveNEW+0. '
              'Unrestricted norm cases include even/odd mixtures; not restricted to old-mask differences. '
              'No three-readout decomposition means ONLY no decomposition in supplied239bank. '
              'Native negatives need independent proof; no all-QUBO or all-parent lower bound.')
    atomic_json(output, report)
    decomposition = three_readout_decompositions(state['payload']['forms'], [w['form'] for w in state['wires']])
    for row in decomposition['records']:
        if row['readouts'] is not None:
            if any(np.any((state['A']@np.asarray(f) < 0) | (state['A']@np.asarray(f) > 1)) for f in row['readouts']):
                raise ValueError('coefficient readout decomposition contains a non-Boolean input')
    report['decomposition'] = decomposition
    atomic_json(output, report)
    problem = prepare_range(state['B'])
    package = ROOT/'tool_envs/cryptominisat_20261026'
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        with SymbolicCountRangeOracle(problem) as oracle:
            for index in (0, 3, 5):
                mask = odd_mask(state['payload']['forms'][index])
                result = oracle.solve(tuple(mask >> i & 1 for i in range(state['n'])), seconds=5, proof_seconds=.5)
                report['range_controls'].append(dict(index=index, result=result))
                atomic_json(output, report)
            if not all(c['result']['form'] is not None for c in report['range_controls']):
                report.update(status='higher_actual_range_control_unresolved_FRONTIER_SKIPPED', seconds=time.monotonic()-started)
                atomic_json(output, report)
                return
            g = prepare(state['B'], state['carry'], [list(f['form']) for f in state['fields']], retained=1)
            for new, retained, mode, budget in ((4, 1, 'odd', 20), (5, 0, 'odd', 30),
                                                (4, 1, 'unrestricted', 20), (5, 0, 'unrestricted', 40)):
                result = solve(problem, state['B'], state['carry'], [list(f) for f in g['forms']], env,
                    retained=retained, at_most=True, new_outputs=new, mask_mode=mode, seconds=budget,
                    range_seconds=3, backend='native_xor', native_package=package,
                    flatten_native_equations=True, range_oracle=oracle)
                report['cases'].append(dict(new_outputs=new, retained=retained, mode=mode, result=result))
                atomic_json(output, report)
                if result['point']:
                    admit_private(report, result['point'], result['point']['new_count_forms'], state, env, output)
                    break
    report.update(status=('VERIFIED_higher_count_gain_NEEDS_independent_admission' if report['useful_candidate'] else
                          'higher_count_frontier_NO_gain_IN_budget_NOT_global_exclusion'), seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('HIGHER_COUNT_FRONTIER', report['status'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output.resolve())

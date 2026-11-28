"""LP-first multi-output count tops on current verified inverse parents.

Cases explicitly enumerate a small literal phase/count bank. They do NOT
stand for all possible physical-affine output phases. Positives stop for
portable typed composition and catalog promotion, not further scouting.
"""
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
from compiler.prescribed_count_top import strict_separator, fit
from compiler.integer_count_range import prepare
from compiler.current_care_technology import pack
from compiler.zero_chart_dyadic_lift import chart
from scripts.current_cell_source import load, EXPECTED
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (
    compile_shared_inverse_leaf, verify_shared_leaf_certificate,
    inverse_leaf_fingerprint, SHARED_CATALOG,
)


def source(modulus):
    current = compile_shared_inverse_leaf(modulus)
    if modulus == 16384:
        state = load(modulus)
        return current, state['parent'], state['B'], state['carry'], [v['form'] for v in state['fields']]
    parent = compile_shared_inverse_leaf(16384)
    parent['verification'] = verify_shared_leaf_certificate(parent)
    words, _physical, carry = chart(parent); n = parent['variables']
    B = ((np.asarray(words, dtype=np.uint64)[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    p = ROOT/'research_results/compact_campaign_20261001/round2204/transport.json'
    transfer = json.loads(p.read_bytes())
    if (transfer['target_parent_fingerprint'] != inverse_leaf_fingerprint(parent)
            or transfer['source_catalog_sha256'] != EXPECTED):
        raise ValueError('current primary-parent transported count frame changed')
    return current, parent, B, carry, [v['form'] for v in transfer['counts']['accepted']]


def run(modulus, output):
    import gurobipy as gp
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound multi-output count checkpoint required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 6
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('all six bounded count-top/legacy high-bit controls required')
    started = time.monotonic(); current, parent, B, carry, forms = source(modulus)
    n = parent['variables']; problem = prepare(B); A = problem['A']
    physical = [(1 << len(B))-1, *map(pack, B.T)]; affine = BinarySpan(tuple(physical)); labels = {}
    for f in forms:
        values = A @ np.asarray(f, dtype=np.int64)
        if np.any((values < 0) | (values > 3)):
            raise ValueError('known retained count failed complete-parent range')
        label = affine.reduce(pack(values//2))[0]
        if label:
            labels.setdefault(label, list(f))
    unpack = lambda col: np.asarray([col >> i & 1 for i in range(len(B))], dtype=np.int64)
    cases = [('whole_carry', carry, [0]*(n+1), [])]
    for i in range(n):
        phase = [0]*(n+1); phase[i+1] = 1
        cases.append((f'carry_XOR_physical_{i}', carry ^ physical[i+1], phase, []))
    for i, f in enumerate(labels.values()):
        cases.append((f'carry_XOR_known_count_{i}', carry ^ pack((A @ np.asarray(f, dtype=np.int64))//2),
                      [0]*(n+1), [f]))
    report = dict(status='multioutput_count_top_running', modulus=modulus,
        source_catalog_sha256=EXPECTED, parent_fingerprint=inverse_leaf_fingerprint(parent),
        current_fingerprint=inverse_leaf_fingerprint(current), parent_variables=n,
        current_child_variables=current['variables'], complete_parent_rows=len(B),
        literal_cases_declared=len(cases), records=[], best=None, catalog_mutated=False,
        uniform_linear_compiler_proved=False,
        scope='Exact raw carry,each one-physical-axis phase,and each one-known-count removal. '
              'Not all physical-affine phases or arbitrary multi-count combinations. '
              'Native LP/MIP negatives remain screens,NOT independently replayed exclusions.')
    atomic_json(output, report); seen = set(); full = physical[0]
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        for name, truth, phase, retained in cases:
            if time.monotonic()-started >= 190:
                break
            if truth > (truth ^ full):
                truth ^= full; phase[0] ^= 1
            if truth in seen:
                continue
            seen.add(truth); H = unpack(truth); budget = current['variables']-n-2-len(retained)
            row = dict(name=name, retained_counts=retained, phase=phase,
                maximum_count_outputs_for_strict_gain=budget, slab_attempts=[])
            screen = strict_separator(problem, H, seconds=.4); row['threshold_screen'] = screen
            if screen['LP_status'] != 2:
                solution = None
                if screen['count_form'] is not None and 2 <= screen['output_bits'] <= budget:
                    solution = dict(form=screen['count_form'], output_bits=screen['output_bits'],
                                    physical_output_cost=screen['output_bits'], backend='exact_separator_construction')
                if solution is None:
                    for bits in range(2, min(6, budget)+1):
                        if time.monotonic()-started >= 190:
                            break
                        result = fit(problem, H, output_bits=bits, environment=env, seconds=1.2)
                        row['slab_attempts'].append(result)
                        if result['form'] is not None:
                            solution = result; break
                if solution is not None:
                    f = solution['form']; bits = solution['output_bits']; counts = A @ np.asarray(f, dtype=np.int64)
                    rebuilt = pack(counts//(1 << bits))
                    for old in retained:
                        rebuilt ^= pack((A @ np.asarray(old, dtype=np.int64))//2)
                    for p, col in zip(phase, physical):
                        if p:
                            rebuilt ^= col
                    if rebuilt != carry:
                        raise ValueError('multi-output count top failed complete carry identity')
                    report.update(best=dict(name=name, form=f, output_bits=bits, retained_counts=retained,
                        phase=phase, physical_output_cost=bits+len(retained),
                        circuit_intermediate_outputs=bits-1, complete_carry_identity_verified=True),
                        predicted_child_variables=n+bits+len(retained)+1,
                        status='FULL_CARE_COUNT_TOP_GAIN_NEEDS_public_typed_composition')
            report['records'].append(row); atomic_json(output, report)
            if report['best'] is not None:
                break
        else:
            report['status'] = 'declared_literal_count_top_cases_finished_NO_gain_NOT_global_exclusion'
    if report['status'] == 'multioutput_count_top_running':
        report['status'] = 'literal_count_top_budget_NOT_infeasibility'
    report.update(literal_cases_tested=len(report['records']), seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('COUNT_TOP', modulus, report['status'], 'cases', len(report['records']), '/', len(cases),
          'gain', report['best'] is not None, flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--modulus', type=int, choices=(16384, 32768), required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); run(a.modulus, a.output.resolve())

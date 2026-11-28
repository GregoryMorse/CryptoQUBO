"""Try retiring three terminal half-weight states using one free carry bit.

Retained majority states define a256-row promised parent domain. Only1024
functional inequalities are needed for feasibility; exact whole19-bit domain
repair and two whole22-bit semantic audits gate any positive. This extends
the earlier <=15-coordinate dense counter scout without relaxing its guard.
"""
from pathlib import Path
import argparse
import copy
import json
import sys
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
import numpy as np
from compiler.binary_fiber_cell_lp import search, repair_promised_domain
from compiler.majority_cell_orientation import extract_circuit, cell_coefficients
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, inverse_leaf_fingerprint, metrics
from scripts.probe_shared_counted_state_cell import projection, instantiate
from scripts.search_functional_two_state_parity import geometry
from scripts.publish_compact_ternary_frontier import independent_check
from scripts.polish_streaming_fixed_leaf import atomic_json


def make_case(source):
    group = tuple(i for i, (a, b) in enumerate(zip(source['left_weights'], source['right_weights']))
                  if (a, b) == (source['modulus'] // 2, 0))
    if source['modulus'] not in (2048, 4096) or len(group) != 3:
        raise ValueError('reviewed2048/4096 terminal half-weight triple required')
    projected = projection(source, group); circuit = extract_circuit(source)
    if any(i in group for c in circuit['cells'] for i in c['inputs']):
        raise ValueError('cannot retire states with retained descendants')
    retained = [i for i in projected['kept'] if i not in circuit['input_axes']]
    inputs = [i for i in circuit['input_axes'] if i in projected['kept']]
    raw_width = len(inputs); d = len(wanted := inputs + retained)
    if not 1 <= raw_width <= 8 or projected['prefix_variables'] != d + 2 or d + 2 > 19:
        raise ValueError('bounded deterministic parent domain required')
    order = [projected['kept'].index(i) for i in wanted] + [d, d + 1]
    updated = copy.copy(projected)
    bits = projected['prefix_bits'][:, order]
    raw = bits[:, :raw_width] @ (1 << np.arange(raw_width)); sort = np.argsort(raw)
    bits = bits[sort]
    if not np.array_equal(np.sort(raw), np.arange(1 << raw_width)):
        raise ValueError('complete free low-input cube required')
    updated.update(prefix_bits=bits, prefix_words=bits @ (1 << np.arange(d + 2)),
        left=tuple(projected['left'][j] for j in order), right=tuple(projected['right'][j] for j in order),
        absorbed_digit_columns=(d + 1,), prefix_coordinate_source_axes=wanted)
    case = geometry(bits[:, :d], bits[:, d], 'first_bit'); case['raw_width'] = raw_width
    mapping = {i: j for j, i in enumerate(wanted)}; domain = [0] * case['matrix'].shape[1]
    for cell in circuit['cells']:
        if cell['output'] in group:
            continue
        q = cell_coefficients(d + 2, mapping[cell['output']], [mapping[i] for i in cell['inputs']], cell['phase'])
        domain = [a + b for a, b in zip(domain, q)]
    case['domain'] = domain
    full_source = np.asarray(source['verification']['all_zero_words'], dtype=np.uint64)
    mask = sum(1 << i for i in projected['con']['free'])
    prefix_source = full_source[(full_source & mask) == 0]
    source_raw = sum((((prefix_source >> i) & 1).astype(np.int64) << j) for j, i in enumerate(inputs))
    prefix_source = prefix_source[np.argsort(source_raw)]
    carry = bits[:, d + 1]
    hints = [carry] + [((prefix_source >> i) & 1).astype(np.int64) for i in group]
    hints += [carry ^ bits[:, j] for j in range(d)]
    return case, updated, hints


def run(output, seconds=90, modulus=4096, resume=None):
    import gurobipy as gp
    if output.exists():
        raise ValueError('fresh source-bound triple-retirement report required')
    source = compile_shared_inverse_leaf(modulus); case, projected, hints = make_case(source)
    warm = None
    if resume is not None:
        saved = json.loads(resume.read_bytes())
        if saved['parent_fingerprint'] != inverse_leaf_fingerprint(source):
            raise ValueError('cannot resume after a source-parent change')
        warm = saved['functional_search']
    report = dict(status='finite_shared_half_triple_retirement_in_progress',
        verified_candidate_parent_portfolio=[source], parent_fingerprint=inverse_leaf_fingerprint(source),
        old_variables=source['variables'], proposed_variables=source['variables'] - 1, emitted_auxiliaries=0,
        retired_group=projected['group'], complete_low_unit_fibers=case['rows'],
        conditional_rows=len(case['matrix']), public_catalog_mutated=False, uniform_linear_recurrence_proved=False,
        records=[dict(candidate=None)])
    def checkpoint(result):
        report['functional_search'] = result
        atomic_json(output, report)
    with gp.Env(params={'OutputFlag': 0, 'ThreadLimit': 1}) as env:
        result = search(case['parents'], case['labels'], env, hints=hints, seconds=seconds,
                        maximum_lps=4096, checkpoint=checkpoint, resume=warm)
    report['functional_search'] = result
    found = result.get('functional_result')
    if found is not None and found.get('status') == 'integer_functional_sat':
        q, domain_audit = repair_promised_domain(case, found['coefficients'], case['domain'], case['raw_width'])
        leaf = instantiate(projected, q)
        leaf.update(source_variables=source['variables'],
            source_variable_count_meaning='original shared parent before one-state retirement',
            source_coordinate_proposal=dict(source_fingerprint=inverse_leaf_fingerprint(source)),
            conditional_cell_audit=domain_audit, conditional_cell_coefficients=q,
            uniform_linear_recurrence_proved=False)
        scalar, vector = independent_check(leaf, maximum_variables=22)
        leaf.update(verification=vector, metrics=metrics(leaf))
        report['records'][0].update(candidate=leaf, independent_scalar_audit=scalar)
        report['status'] = 'finite_shared_half_triple_retirement_independently_verified'
    else:
        report['status'] = 'finite_shared_half_triple_retirement_no_positive'
    atomic_json(output, report)
    print('RETIRE', result['status'], 'queries', len(result['iterations']),
          'QUBO_LPs', sum('solver_status' in r for r in result['iterations']), 'conflicts',len(result['exact_Farkas_conflicts']),
          'threshold_conflicts', len(result['exact_classifier_conflicts']),
          'candidate', report['records'][0]['candidate'] is not None, flush=True)
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=90)
    p.add_argument('--modulus', type=int, choices=(2048, 4096), default=4096)
    p.add_argument('--controls', type=Path)
    p.add_argument('--resume', type=Path)
    a = p.parse_args()
    if a.controls is not None:
        import xml.etree.ElementTree as ET
        suites = list(ET.parse(a.controls).getroot().iter('testsuite'))
        if not suites or any(int(s.get('errors', '0')) or int(s.get('failures', '0')) for s in suites):
            raise ValueError('passing binary-fiber controls required before experiment')
    run(a.output, a.seconds, a.modulus, a.resume)

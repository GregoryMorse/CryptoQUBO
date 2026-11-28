"""Full maxQ2 three-input technology mapping on generated count states."""
from pathlib import Path
import argparse
import copy
import json
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.optimal_count_gate import search
from compiler.three_input_parity_cells import verify as verify_cell
from compiler.affine_count_circuit import expression, add, scale, literal
from compiler.butterfly_rewriter import program_for
from compiler.certified_cell_program import coefficients, verify_leaf_program
from compiler.current_care_technology import pack
from scripts.current_cell_source import load, EXPECTED
from scripts.probe_multioutput_count_top import source
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, inverse_leaf_fingerprint, metrics, shared_leaf_rank, verify_shared_leaf_certificate,
)


def candidate(parent, spec):
    old, m = parent['variables'], parent['modulus']
    cell = spec['technology_cell']
    verify_cell(cell)
    k, g = len(spec['count_forms']), cell['physical_state_cost']
    n = old+k+g+1
    if n > 48 or old > 40 or m > 16384 or spec['physical_output_cost'] != k+g:
        raise ValueError('bounded honest physical technology size required')
    program = copy.deepcopy(program_for(parent))
    program['variables'] = n
    prefix = inverse_leaf_fingerprint(parent)[:24]
    for j, f in enumerate(spec['count_forms']):
        root = expression(f[0], [*[(i, v) for i, v in enumerate(f[1:]) if v], (old+j, -2)])
        program['atoms'].append(dict(id=f'technology_count:{prefix}:{j}', kind='integer_root', form=root))
    ports = []
    for part in spec['technology_inputs']:
        if part['kind'] == 'count_state':
            ports.append(expression(0, [(old+part['index'], 1)]))
        else:
            f = part['form']
            ports.append(expression(f[0], [(i, v) for i, v in enumerate(f[1:]) if v]))
    ports += [expression()]*(3-len(ports))
    for j, gate in enumerate(cell['gates']):
        output = expression(0, [(old+k+j, 1)])
        residual = add(*(literal(ports[i], flip) for i, flip in zip(gate['inputs'], gate['phases'])),
                       scale(literal(output, gate['output_phase']), -2))
        program['atoms'].append(dict(id=f'technology_cell:{prefix}:{j}', kind='integer_root', form=residual))
        ports.append(output)
    mask = [*spec['count_output_mask'], *cell['decoder_output_mask']]
    point = dict(modulus=2*m, target=1, variables=n, coefficients=coefficients(program),
        certified_cell_program=program,
        left_offset=(parent['left_offset']+m*spec['phase'][0]) % (2*m),
        left_weights=[*(w+m*a for w, a in zip(parent['left_weights'], spec['phase'][1:])), *([m]*(k+g)), m],
        right_offset=parent['right_offset'],
        right_weights=[*parent['right_weights'], *[m*(1-a) for a in mask], m],
        interface='two_overlapping_linear_residue_decoders', legacy_disjoint_radix_entry=False,
        construction='research_three_input_count_technology_lift',
        parent_fingerprint=inverse_leaf_fingerprint(parent), count_technology_spec=spec,
        internal_research_only_NOT_catalog_eligible=True, uniform_linear_recurrence_proved=False)
    point['auxiliary_bits'] = sum(not a and not b for a, b in zip(point['left_weights'], point['right_weights']))
    verify_leaf_program(point)
    return point


def arithmetic(parent, B, target, p):
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    sums = [A @ f for f in p['count_forms']]
    if any(np.any((s < 0) | (s > 3)) for s in sums):
        raise ValueError('count lost full-care range')
    states = [s//2 for s in sums]
    ports = [states[t['index']] if t['kind'] == 'count_state' else A @ t['form'] for t in p['technology_inputs']]
    ports += [np.zeros(len(B), dtype=np.int64)]*(3-len(ports))
    if any(np.any((a != 0) & (a != 1)) for a in ports):
        raise ValueError('technology virtual input is not Boolean on parent care')
    cell = p['technology_cell']
    for gate in cell['gates']:
        parts = [ports[i] ^ flip for i, flip in zip(gate['inputs'], gate['phases'])]
        S = sum(parts, np.zeros(len(B), dtype=np.int64))
        output = (S//2) ^ gate['output_phase']
        if np.any((S-2*(output ^ gate['output_phase']) < 0) | (S-2*(output ^ gate['output_phase']) > 1)):
            raise ValueError('technology root graph failed')
        ports.append(output)
    outputs = [*states, *ports[3:]]
    mask = [*p['count_output_mask'], *cell['decoder_output_mask']]
    signal = (A @ p['phase']) & 1
    for active, output in zip(mask, outputs):
        if active:
            signal ^= output
    if pack(signal) != target or p['physical_output_cost'] != len(outputs):
        raise ValueError('technology independent full carry or physical accounting failed')
    m = parent['modulus']
    left = parent['left_offset']+B @ np.asarray(parent['left_weights'])
    right = parent['right_offset']+B @ np.asarray(parent['right_weights'])
    total = sum(outputs, np.zeros(len(B), dtype=np.int64))
    inactive = sum((v for v, active in zip(outputs, mask) if not active), np.zeros(len(B), dtype=np.int64))
    pairs = set()
    for orbit in (0, 1):
        L = (left+m*(A @ p['phase']+total+orbit)) % (2*m)
        R = (right+m*(inactive+orbit)) % (2*m)
        if np.any(L*R % (2*m) != 1):
            raise ValueError('technology lifted inverse arithmetic failed')
        pairs.update(zip(map(int, L), map(int, R)))
    if pairs != {(x, pow(x, -1, 2*m)) for x in range(1, 2*m, 2)}:
        raise ValueError('technology lift misses inverse unit pairs')
    return dict(complete_inverse_pairs_verified=len(pairs),
                physical_variables=parent['variables']+len(outputs)+1, all_intermediate_states_charged=True)


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound technology checkpoint required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) != 12
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('all twelve finite optimal/cell/full-alphabet controls required')
    started = time.monotonic()
    report = dict(status='full_count_technology_synthesis_running', source_catalog_sha256=EXPECTED,
        cases=[], useful_candidates=[], catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='ALLthree-input Boolean parity cells,all corrective counts,and old-integer Boolean reuse. '
              'Technology cells intrinsicallymaxQ2;assembled coefficients are measured,NOT assumed bounded2. '
              'Finite known-bank optimum,not a uniform multiplier or global QUBO optimum.')
    atomic_json(output, report)
    for tag in ('embedded32768', 'primary32768', 'raw16384'):
        if tag == 'embedded32768':
            state = load(32768)
            current, parent, B, target = state['leaf'], state['parent'], state['B'], state['carry']
            forms = [list(f['form']) for f in state['fields']]
        else:
            current, parent, B, target, forms = source(16384 if tag == 'raw16384' else 32768)
            if tag == 'primary32768':
                p = ROOT/'research_results/compact_campaign_20261001/round2234/audit.json'
                data = json.loads(p.read_bytes())
                if data['parent_fingerprint'] != inverse_leaf_fingerprint(parent):
                    raise ValueError('primary count bank is stale')
                forms = data['prefix_forms']
        result = search(B, target, forms, seconds=110, all_three_input_cells=True)
        case = dict(tag=tag, parent_fingerprint=inverse_leaf_fingerprint(parent),
                    current_fingerprint=inverse_leaf_fingerprint(current), result=result,
                    incumbent_variables=current['variables'], incumbent_metrics=metrics(current))
        if result['point'] is not None:
            spec = result['point']
            replay = arithmetic(parent, B, target, spec)
            case['arithmetic'] = replay
            if replay['physical_variables'] <= current['variables']:
                proposed = candidate(parent, spec)
                case['candidate_metrics'] = metrics(proposed)
                case['candidate_rank'] = list(shared_leaf_rank(proposed))
                if shared_leaf_rank(proposed) < shared_leaf_rank(current):
                    path = output.parent/f'{tag}_candidate.json'
                    if not spec['technology_cell']['physical_state_cost']:
                        from compiler.general_count_dyadic_lift import construct, attach
                        typed = attach(parent, construct(parent, spec['count_forms'], spec['phase']))
                        if inverse_leaf_fingerprint(typed) != inverse_leaf_fingerprint(proposed):
                            raise ValueError('linear baseline differs from supported portable count composition')
                        typed['verification'] = verify_shared_leaf_certificate(typed)
                        proposed = typed
                        case['public_typed_proof_verified'] = True
                    else:
                        case['public_typed_proof_verified'] = False
                    atomic_json(path, proposed)
                    report['useful_candidates'].append(dict(tag=tag, candidate_file=str(path.relative_to(ROOT)),
                        metrics=metrics(proposed), variables=proposed['variables'],
                        public_typed_proof_verified=case['public_typed_proof_verified']))
        report['cases'].append(case)
        atomic_json(output, report)
        if report['useful_candidates']:
            break
    report['status'] = ('COUNT_TECHNOLOGY_useful_candidate_NEEDS_independent_admission' if report['useful_candidates'] else
                        'finite_full_three_input_count_technology_NO_useful_gain')
    report['seconds'] = time.monotonic()-started
    atomic_json(output, report)
    print('COUNT_TECHNOLOGY', report['status'], 'useful', report['useful_candidates'], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    run(parser.parse_args().output.resolve())

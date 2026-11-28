"""Two-output affine count resynthesis with no fixed cell bank or coefficient cap."""
from pathlib import Path
from itertools import combinations
import argparse
import copy
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.gray_count_range import solve, subset_cnf
from compiler.integer_count_range import prepare
from compiler.zero_chart_dyadic_lift import chart, energy
from compiler.affine_count_circuit import expression
from compiler.certified_cell_program import coefficients, verify_leaf_program
from compiler.certified_cell_gauge import zero_word_gauge_choice, transform_program
from compiler.affine_port_lift_certificate import MATERIAL, KINDS
from scripts.certify_affine_root_enumeration import replay_rup
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    verify_shared_leaf_certificate, inverse_leaf_fingerprint, metrics, residues)


def proposal(parent, payload, selected, result, words):
    n, m = parent['variables'], parent['modulus']
    remaining = [f for i, f in enumerate(payload['forms']) if i not in selected]
    gap = result.get('output_gap')
    blocks = [dict(form=f, weights=[2]) for f in remaining]+[dict(form=result['form'], weights=[gap] if gap else [2, 4])]
    width = n+sum(len(b['weights']) for b in blocks)+1
    program = copy.deepcopy(parent['certified_cell_program'])
    program['variables'] = width
    axis = n
    for j, block in enumerate(blocks):
        block['axes'] = list(range(axis, axis+len(block['weights'])))
        terms = [(i, v) for i, v in enumerate(block['form'][1:]) if v]
        terms += [(i, -w) for i, w in zip(block['axes'], block['weights'])]
        program['atoms'].append(dict(id='arbitrary_gray_packet:'+str(j), kind='integer_root',
            form=expression(block['form'][0], terms)))
        axis += len(block['weights'])
    phase = [a ^ b for a, b in zip(payload['phase'], result['phase'])]
    point = dict(modulus=2*m, target=1, variables=width, auxiliary_bits=0,
        coefficients=coefficients(program), certified_cell_program=program,
        left_offset=(parent['left_offset']+m*phase[0]) % (2*m),
        left_weights=[*(v+m*p for v, p in zip(parent['left_weights'], phase[1:])), *([m]*(width-n))],
        right_offset=parent['right_offset'], right_weights=[*parent['right_weights'], *([0]*(width-n-1)), m])
    verify_leaf_program(point)
    extensions, covered = [], set()
    for old_word in map(int, words):
        new_word = old_word
        for block in blocks:
            value = block['form'][0]+sum(a*(old_word >> i & 1) for i, a in enumerate(block['form'][1:]))
            if len(block['weights']) == 1:
                weight = block['weights'][0]
                if value not in (0, 1, weight, weight+1):
                    raise ValueError('gapped-count block violates complete actual-parent range')
                digits = [int(value >= weight)]
            else:
                if not 0 <= value <= 7 or block['weights'] != [2, 4]:
                    raise ValueError('binary-count block violates complete actual-parent range')
                digits = [(value >> 1) & 1, (value >> 2) & 1]
            for digit, index in zip(digits, block['axes']):
                new_word |= digit << index
        for orbit in (0, 1):
            full = new_word | (orbit << (width-1))
            x, y = residues(point, [full >> i & 1 for i in range(width)])
            if energy(point['coefficients'], width, full) or x*y % (2*m) != 1:
                raise ValueError('arbitrary packet fails whole arithmetic/energy replay')
            extensions.append(full)
            covered.add((x, y))
    if covered != {(x, pow(x, -1, 2*m)) for x in range(1, 2*m, 2)} or len(set(extensions)) != m:
        raise ValueError('packet misses or repeats an arithmetic witness')
    gauge, score = zero_word_gauge_choice(point, extensions)
    point = transform_program(point, gauge)
    point['metrics'] = metrics(point)
    return dict(point=point, blocks=blocks, phase=phase, gauge=gauge,
        parent={k: parent[k] for k in (*MATERIAL, *KINDS, 'certified_cell_program') if k in parent},
        complete_unit_pairs=len(covered), globally_nonnegative_program_replayed=True,
        complete_zero_graph_by_unique_binary_count_digits=True,
        portable_mixed_count_certificate_NOT_yet_implemented=True,
        MUST_NOT_publish_under_stale_affine_port_lift=True)


def run(output, *, output_gap=None):
    if output.exists() or sha(SHARED_CATALOG) != 'd9d876093f39b856e520ebd5c5416789ce2351b942a23b83a45e12defbfcd796':
        raise ValueError('fresh exact post-readout catalog required')
    started = time.monotonic()
    leaf = compile_shared_inverse_leaf(32768)
    payload = leaf['affine_port_lift']
    parent = copy.deepcopy(payload['parent'])
    parent['verification'] = verify_shared_leaf_certificate(parent)
    zeros, _, _ = chart(parent)
    words = np.asarray(zeros, dtype=np.uint64)
    n = parent['variables']
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    problem = prepare(B)
    A = problem['A']
    counts = [A@np.asarray(f, dtype=np.int64)//2 for f in payload['forms']]
    if len(counts) != 7:
        raise ValueError('reviewed seven-root frontier required')
    if output_gap is None:
        selected_sets = [tuple(range(7))]+list(combinations(range(7), 6))
        selected_sets += [tuple(sorted({i, (i+1) % 7, (i+2) % 7})) for i in range(7)]
    else:
        if output_gap not in (3, 4, 5):
            raise ValueError('reviewed joint-phase gap3/4/5 frontier scout required')
        selected_sets = list(combinations(range(7), 2))
    report = dict(status='arbitrary_Gray_count_exchange_running', source_catalog_sha256=sha(SHARED_CATALOG),
        source_fingerprint=inverse_leaf_fingerprint(leaf), parent_fingerprint=inverse_leaf_fingerprint(parent),
        parent_variables=n, complete_parent_rows=len(B), declared_selected_sets=[list(s) for s in selected_sets],
        unrestricted_integer_affine_count_within0_to7=output_gap is None,
        output_gap=output_gap, affine_phase_chosen_jointly=True, coefficient_cap_imposed=False,
        cases=[], proposal=None, catalog_mutated=False, uniform_linear_compiler_proved=False)
    atomic_json(output, report)
    for selected in selected_sets:
        target = sum(counts[j] for j in selected) % 2
        result = solve(problem, target, seconds=5 if output_gap is None else 3, output_gap=output_gap)
        case = dict(selected=list(selected), result=result)
        if result['form'] is not None:
            report['proposal'] = proposal(parent, payload, selected, result, words)
        elif result['status'] in ('exact_THIS_two_output_Gray_count_excluded', 'exact_THIS_gapped_single_count_excluded'):
            clauses, variables = subset_cnf(problem, target, result['encoded_row_indices_in_order'], output_gap=output_gap)
            if len(clauses) != result['CNF_clauses'] or variables != result['CNF_variables']:
                raise ValueError('saved Gray exclusion is not independently reconstructible')
            case['fresh_RUP_replay'] = replay_rup(clauses, result['proof_lines'], variables)
        report['cases'].append(case)
        atomic_json(output, report)
        print('ARBITRARY_GRAY_COUNT', selected, result['status'], 'seconds', result['seconds'], flush=True)
        if report['proposal'] is not None:
            break
    report.update(status='finite_arbitrary_Gray_count_exchange_finished', seconds=time.monotonic()-started,
        all_declared_selected_sets_tested=len(report['cases']) == len(selected_sets))
    atomic_json(output, report)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--output-gap', type=int)
    args = p.parse_args()
    run(args.output, output_gap=args.output_gap)

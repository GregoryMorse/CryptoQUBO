"""Cheap coupled two-output packets beyond independent count-clique pairs.

S=A+B+w lies in0..7 for any two verified0..3 counts and Boolean w.
P(S-2u-4v) has unique binary digits and decoded parityu XORv. Look up
that complete-care truth column directly in affine+old-state span.
An improved material is NOT published until a portable block proof exists.
"""
from pathlib import Path
from itertools import combinations_with_replacement
import argparse
import copy
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.binary_count_packets import gray_sum_two_counts_plus_bit, coordinates_if_in_span
from compiler.integer_count_range import prepare, verify
from compiler.zero_chart_dyadic_lift import chart, energy
from compiler.certified_cell_program import coefficients, verify_leaf_program
from compiler.affine_count_circuit import expression
from compiler.certified_cell_gauge import zero_word_gauge_choice, transform_program
from compiler.affine_port_lift_certificate import MATERIAL, KINDS
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, compile_shared_inverse_leaf, verify_shared_leaf_certificate, metrics, residues


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != '3eb6a6d32e68259d9b78fe456e6d78712c0d0e68d4fbe021c5db5a7ac5632462':
        raise ValueError('fresh reviewed coupled-counter source required')
    started = time.monotonic()
    leaf = compile_shared_inverse_leaf(32768)
    payload = leaf['affine_port_lift']
    parent = copy.deepcopy(payload['parent'])
    parent['verification'] = verify_shared_leaf_certificate(parent)
    zeros, columns, _ = chart(parent)
    words = np.asarray(zeros, dtype=np.uint64)
    n = parent['variables']
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    problem = prepare(B)
    A = problem['A']
    old_values = [A@np.asarray(f, dtype=np.int64) for f in payload['forms']]
    span = BinarySpan(((1 << len(B))-1, *columns, *(bit_column(v//2) for v in old_values)))
    if len(span.basis) != n+1+len(old_values):
        raise ValueError('reviewed affine and old-state columns are not independent')
    bank_source = ROOT/'research_results/compact_campaign_20261001/round2074/bank.json'
    wire_source = ROOT/'research_results/compact_campaign_20261001/round2076/cosets.json'
    bank, wires = json.loads(bank_source.read_bytes()), json.loads(wire_source.read_bytes())
    if any(p['source_catalog_sha256'] != sha(SHARED_CATALOG) for p in (bank, wires)):
        raise ValueError('packet inputs have different reviewed catalogs')
    forms = []
    for group in bank['class_pools']:
        forms.append(min(group['forms'], key=lambda f: (max(map(abs, f)), sum(map(abs, f)), f)))
    forms += payload['forms']
    forms = [list(f) for f in dict.fromkeys(map(tuple, forms))]
    if len(forms) > 48:
        raise ValueError('reviewed finite packet seed count exceeded')
    counts = []
    for form in forms:
        if not verify(problem, tuple(v & 1 for v in form[1:]), form):
            raise ValueError('packet seed count fails complete actual-parent range replay')
        values = A@np.asarray(form, dtype=np.int64)
        low, high = bit_column(values % 2), bit_column(values//2)
        counts.append(dict(form=form, low=low, high=high))
        counts.append(dict(form=[3-form[0], *[-v for v in form[1:]]],
            low=low ^ ((1 << len(B))-1), high=high ^ ((1 << len(B))-1)))
    Boolean_wires = []
    for row in wires['wires']:
        form = row['form']
        if len(form) != n+1 or any(type(v) is not int for v in form) or sum(map(abs, form)) >= 2**20:
            raise ValueError('packet input requires an aligned exact bounded Boolean form')
        values = A@np.asarray(form, dtype=np.int64)
        if np.any((values != 0) & (values != 1)):
            raise ValueError('packet input wire is not Boolean on actual complete care')
        Boolean_wires.append(dict(form=form, truth=bit_column(values)))
    report = dict(status='coupled_count_packet_scout_running', source_catalog_sha256=sha(SHARED_CATALOG),
        input_bank_sha256=sha(bank_source), input_wires_sha256=sha(wire_source),
        parent_variables=n, complete_parent_rows=len(B), oriented_seed_counts=len(counts),
        Boolean_wires=len(Boolean_wires), candidate_packets_tested=0, matching_span=0,
        declared_family_size=len(counts)*(len(counts)+1)//2*len(Boolean_wires),
        productive_packets=0, best=None, proposal=None, catalog_mutated=False,
        uniform_linear_compiler_proved=False)
    search_started = time.monotonic()
    best_score = None
    for i, j in combinations_with_replacement(range(len(counts)), 2):
        left, right = counts[i], counts[j]
        for k, wire in enumerate(Boolean_wires):
            if time.monotonic()-search_started > 70 or report['candidate_packets_tested'] >= 600000:
                break
            report['candidate_packets_tested'] += 1
            target = gray_sum_two_counts_plus_bit(left['low'], left['high'], right['low'], right['high'], wire['truth'])
            word = coordinates_if_in_span(span.basis, target)
            if word is None:
                continue
            report['matching_span'] += 1
            selected = [j for j in range(len(old_values)) if word >> (n+1+j) & 1]
            if len(selected) < 3:
                continue
            report['productive_packets'] += 1
            form = [a+b+c for a, b, c in zip(left['form'], right['form'], wire['form'])]
            score = (-len(selected), max(map(abs, form)), sum(map(abs, form)))
            if best_score is None or score < best_score:
                best_score = score
                report['best'] = dict(seed_indices=[i, j], wire_index=k, form=form, selected=selected,
                    affine_delta=[word >> t & 1 for t in range(n+1)])
        if time.monotonic()-search_started > 70 or report['candidate_packets_tested'] >= 600000:
            break
    if report['best'] is not None:
        best = report['best']
        remaining = [f for j, f in enumerate(payload['forms']) if j not in best['selected']]
        blocks = [dict(form=f, weights=[2]) for f in remaining]+[dict(form=best['form'], weights=[2, 4])]
        width = n+sum(len(b['weights']) for b in blocks)+1
        program = copy.deepcopy(parent['certified_cell_program'])
        program['variables'] = width
        axis = n
        for j, block in enumerate(blocks):
            block['axes'] = list(range(axis, axis+len(block['weights'])))
            terms = [(i, v) for i, v in enumerate(block['form'][1:]) if v]
            terms += [(i, -w) for i, w in zip(block['axes'], block['weights'])]
            program['atoms'].append(dict(id='coupled_packet:'+str(j), kind='integer_root',
                form=expression(block['form'][0], terms)))
            axis += len(block['weights'])
        phase = [a ^ b for a, b in zip(payload['phase'], best['affine_delta'])]
        m = parent['modulus']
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
                if not 0 <= value < 2**(len(block['weights'])+1):
                    raise ValueError('coupled packet violates complete-parent binary-count range')
                for j, index in enumerate(block['axes']):
                    new_word |= ((value >> (j+1)) & 1) << index
            for orbit in (0, 1):
                full = new_word | (orbit << (width-1))
                x, y = residues(point, [full >> i & 1 for i in range(width)])
                if energy(point['coefficients'], width, full) or x*y % (2*m) != 1:
                    raise ValueError('packet composition fails independent whole arithmetic/energy replay')
                covered.add((x, y))
                extensions.append(full)
        if covered != {(x, pow(x, -1, 2*m)) for x in range(1, 2*m, 2)} or len(set(extensions)) != m:
            raise ValueError('coupled packet omits or repeats a unit-pair witness')
        gauge, score = zero_word_gauge_choice(point, extensions)
        point = transform_program(point, gauge)
        point['metrics'] = metrics(point)
        report['proposal'] = dict(point=point, blocks=blocks, phase=phase, gauge=gauge,
            parent={k: parent[k] for k in (*MATERIAL, *KINDS, 'certified_cell_program') if k in parent},
            complete_unit_pairs=len(covered), globally_nonnegative_program_replayed=True,
            complete_zero_graph_by_unique_binary_count_digits=True,
            portable_mixed_count_certificate_NOT_yet_implemented=True,
            MUST_NOT_publish_under_a_stale_affine_port_lift=True)
    report.update(status='finite_coupled_count_packet_scout_finished', seconds=time.monotonic()-started,
                  entire_declared_family_completed=report['candidate_packets_tested']==report['declared_family_size'],
                  search_seconds=time.monotonic()-search_started)
    atomic_json(output, report)
    print('COUPLED_COUNT_PACKETS', report['candidate_packets_tested'], report['productive_packets'],
        None if report['proposal'] is None else (point['variables'], point['metrics']), 'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output)

"""Joint outside-coset exchanges of one-output counts and binary counters."""
from pathlib import Path
from itertools import combinations_with_replacement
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
from compiler.costed_cell_cosets import best_exchange
from compiler.binary_count_packets import gray_sum_two_counts_plus_bit
from compiler.majority_polarity_ports import orbit_wires
from compiler.zero_chart_dyadic_lift import chart, energy
from compiler.affine_count_circuit import expression
from compiler.certified_cell_program import coefficients, verify_leaf_program
from compiler.certified_cell_gauge import zero_word_gauge_choice, transform_program
from compiler.affine_port_lift_certificate import MATERIAL, KINDS
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    verify_shared_leaf_certificate, inverse_leaf_fingerprint, residues, metrics)


def prototype(parent, payload, blocks, selected, phase, words):
    n, m = parent['variables'], parent['modulus']
    blocks = [dict(form=f, weights=[2]) for i, f in enumerate(payload['forms']) if i not in selected]+copy.deepcopy(blocks)
    width = n+sum(len(b['weights']) for b in blocks)+1
    program = copy.deepcopy(parent['certified_cell_program']); program['variables'] = width; axis = n
    for j, block in enumerate(blocks):
        if block['weights'] not in ([2], [2, 4]):
            raise ValueError('unique binary one/two-output blocks required')
        block['axes'] = list(range(axis, axis+len(block['weights']))); axis += len(block['weights'])
        terms = [(i, v) for i, v in enumerate(block['form'][1:]) if v]
        terms += [(i, -w) for i, w in zip(block['axes'], block['weights'])]
        program['atoms'].append(dict(id='costed_binary_packet:'+str(j), kind='integer_root',
            form=expression(block['form'][0], terms)))
    phase = [a ^ b for a, b in zip(payload['phase'], phase)]
    point = dict(modulus=2*m, target=1, variables=width, auxiliary_bits=0,
        coefficients=coefficients(program), certified_cell_program=program,
        left_offset=(parent['left_offset']+m*phase[0]) % (2*m),
        left_weights=[*(v+m*p for v, p in zip(parent['left_weights'], phase[1:])), *([m]*(width-n))],
        right_offset=parent['right_offset'], right_weights=[*parent['right_weights'], *([0]*(width-n-1)), m])
    verify_leaf_program(point); zeros = []; covered = set()
    for word in map(int, words):
        extension = word
        for block in blocks:
            value = block['form'][0]+sum(v*(word >> i & 1) for i, v in enumerate(block['form'][1:]))
            if not 0 <= value < 1 << (len(block['weights'])+1):
                raise ValueError('binary block failed its complete-parent count range')
            for j, axis in enumerate(block['axes']):
                extension |= ((value >> (j+1)) & 1) << axis
        for orbit in (0, 1):
            full = extension | (orbit << (width-1))
            x, y = residues(point, [full >> i & 1 for i in range(width)])
            if energy(point['coefficients'], width, full) or x*y % (2*m) != 1:
                raise ValueError('joint binary-block child violates arithmetic or energy')
            zeros.append(full); covered.add((x, y))
    if len(zeros) != len(set(zeros)) or len(zeros) != m or covered != {(x, pow(x, -1, 2*m)) for x in range(1, 2*m, 2)}:
        raise ValueError('joint binary blocks lose or duplicate a unit-pair zero')
    gauge, _score = zero_word_gauge_choice(point, zeros); point = transform_program(point, gauge)
    point['metrics'] = metrics(point)
    return dict(point=point, blocks=blocks, phase=phase, gauge=gauge,
        parent={k: copy.deepcopy(parent[k]) for k in (*MATERIAL, *KINDS, 'certified_cell_program') if k in parent},
        complete_unit_pairs=len(covered), complete_zero_words_before_gauge=sorted(zeros),
        complete_zero_graph_by_unique_binary_count_digits=True,
        portable_mixed_count_block_certificate_NOT_yet_implemented=True,
        MUST_NOT_publish_under_stale_single_output_proof=True)


def run(output, modulus):
    if (output.exists() or modulus not in (16384, 32768)
            or sha(SHARED_CATALOG) != 'd9d876093f39b856e520ebd5c5416789ce2351b942a23b83a45e12defbfcd796'):
        raise ValueError('fresh source-bound costed counter exchange required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 14
            or any(int(s.get(k, 0)) for s in suites for k in ('errors', 'failures', 'skipped'))):
        raise ValueError('all14 costed/exact-counter controls must pass')
    started = time.monotonic(); leaf = compile_shared_inverse_leaf(modulus)
    payload = leaf['affine_port_lift']; parent = copy.deepcopy(payload['parent'])
    parent['verification'] = verify_shared_leaf_certificate(parent)
    zeros, physical, _carry = chart(parent); n = parent['variables']; words = np.asarray(zeros, dtype=np.uint64)
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B)); full = (1 << len(B))-1
    old = [bit_column((A @ np.asarray(f, dtype=np.int64))//2) for f in payload['forms']]
    affine = BinarySpan((full, *physical)); source_hashes = {}
    source = ROOT/f'research_results/compact_campaign_20261001/round2138/recovered{modulus}.json'
    saved = json.loads(source.read_bytes())
    if (saved['parent_fingerprint'] != inverse_leaf_fingerprint(parent)
            or saved['source_fingerprint'] != inverse_leaf_fingerprint(leaf)):
        raise ValueError('count bank uses a different actual parent or leaf')
    source_hashes[str(source.relative_to(ROOT))] = sha(source)
    canonical = lambda f: min(tuple(f), (3-f[0], *[-v for v in f[1:]]))
    current_keys = {canonical(f) for f in payload['forms']}; fields = []; groups = {}
    for item in saved['count_bank']:
        form = tuple(item['form'])
        if (len(form) != n+1 or any(type(v) is not int for v in form)
                or sum(map(abs, form)) >= 2**20 or 2*form[0]+sum(form[1:]) != 3):
            raise ValueError('bounded centered integer count required')
        values = A @ np.asarray(form, dtype=np.int64)
        if np.any((values < 0) | (values > 3)):
            raise ValueError('recovered count failed independent complete-parent range')
        field = dict(form=form, complement=(3-form[0], *[-v for v in form[1:]]),
            low=bit_column(values & 1), high=bit_column(values//2), current=form in current_keys)
        fields.append(field); groups.setdefault(affine.reduce(field['high'])[0], []).append(len(fields)-1)
    current = [i for i, f in enumerate(fields) if f['current']]
    score = lambda i: (max(map(abs, fields[i]['form'])), sum(map(abs, fields[i]['form'])), fields[i]['form'])
    representatives = sorted({*current, *(min(v, key=score) for v in groups.values())})
    if len(current) != len(current_keys) or not 3 <= len(fields) <= 128:
        raise ValueError('bounded bank containing every actual current count required')
    known = {}
    def add_wire(form):
        if (len(form) != n+1 or any(type(v) is not int for v in form)
                or sum(map(abs, form)) >= 2**20 or 2*form[0]+sum(form[1:]) != 1):
            raise ValueError('bounded centered affine Boolean readout required')
        form = min(tuple(form), (1-form[0], *[-v for v in form[1:]]))
        if form in known:
            return
        values = A @ np.asarray(form, dtype=np.int64)
        if np.any((values != 0) & (values != 1)):
            raise ValueError('readout failed exact complete actual-parent replay')
        known[form] = dict(form=form, complement=(1-form[0], *[-v for v in form[1:]]), truth=bit_column(values))
    if modulus == 32768:
        wire_source = ROOT/'research_results/compact_campaign_20261001/round2086/cosets.json'
        if sha(wire_source) != '1a5ccb42e79b6cb46f07cb8cac9bf00d3f2e2aa2493a0a8a3bcd9a7e700193ac':
            raise ValueError('reviewed141-readout bank changed')
        data = json.loads(wire_source.read_bytes())
        if data['parent_fingerprint'] != inverse_leaf_fingerprint(parent):
            raise ValueError('readout source has a different actual parent')
        source_hashes[str(wire_source.relative_to(ROOT))] = sha(wire_source)
        for row in data['wires']:
            add_wire(row['form'])
    else:
        available, added, _audit = orbit_wires(parent, list(map(int, words)))
        for wire in (*available, *added):
            form = [wire['form']['constant']]+[0]*n
            for i, value in wire['form']['terms']:
                form[i+1] += value
            add_wire(form)
    wires = list(known.values())
    report = dict(status='costed_counter_exchange_running', modulus=modulus,
        source_catalog_sha256=sha(SHARED_CATALOG), source_fingerprint=inverse_leaf_fingerprint(leaf),
        parent_fingerprint=inverse_leaf_fingerprint(parent), source_files_sha256=source_hashes,
        complete_parent_rows=len(B), one_output_count_forms=len(fields), known_Boolean_readouts=len(wires),
        counter_current_forms=len(current), counter_class_forms=len(representatives), stages=[],
        candidate=None, proposal=None, catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='Single or PAIR choices: all recovered one-output counts(cost1) and binary2/4counters(cost2) over CURRENT/class-representative count pairs plus verified known readouts. Individual outside-old-span cells retained so they may cancel jointly. Finite-bank variable-cardinality search, not all coefficient ties or circuits.')
    atomic_json(output, report); search_started = time.monotonic(); deadline = search_started+60
    def cells():
        for i, field in enumerate(fields):
            yield field['high'], 1, dict(kind='count', index=i)
        for name, indices in (('current_counter_cells', current), ('class_counter_cells', representatives)):
            stage = dict(name=name, generated=0, complete=False,
                declared=2*len(indices)*(len(indices)+1)*len(wires)); report['stages'].append(stage)
            for i, j in combinations_with_replacement(indices, 2):
                for count_flip in (0, 1):
                    b0 = fields[j]['low'] ^ (full if count_flip else 0)
                    b1 = fields[j]['high'] ^ (full if count_flip else 0)
                    for w, wire in enumerate(wires):
                        for wire_flip in (0, 1):
                            if time.monotonic() >= deadline:
                                report['generator_budget_NOT_infeasibility'] = True; return
                            truth = gray_sum_two_counts_plus_bit(fields[i]['low'], fields[i]['high'],
                                b0, b1, wire['truth'] ^ (full if wire_flip else 0))
                            stage['generated'] += 1
                            yield truth, 2, dict(kind='binary_counter', indices=[i, j],
                                second_complement=count_flip, wire=w, wire_complement=wire_flip)
            stage['complete'] = stage['generated'] == stage['declared']
    result = best_exchange((full, *physical), old, cells())
    report['exchange'] = result
    report['complete_declared_bank'] = (not report.get('generator_budget_NOT_infeasibility')
        and result['iterator_completed'] and len(report['stages']) == 2 and all(s['complete'] for s in report['stages']))
    if result['best'] is not None:
        best = result['best']; blocks = []
        for description, cost in zip(best['cells'], best['cell_costs']):
            if description['kind'] == 'count':
                block = dict(form=list(fields[description['index']]['form']), weights=[2])
            else:
                i, j = description['indices']; wire = wires[description['wire']]
                parts = [fields[i]['form'], fields[j]['complement'] if description['second_complement'] else fields[j]['form'],
                         wire['complement'] if description['wire_complement'] else wire['form']]
                block = dict(form=[sum(p[t] for p in parts) for t in range(n+1)], weights=[2, 4])
            if len(block['weights']) != cost:
                raise ValueError('physical output-cost accounting changed')
            blocks.append(block)
        phase = [best['affine_phase_word'] >> i & 1 for i in range(n+1)]
        report['proposal'] = prototype(parent, payload, blocks, best['selected'], phase, words)
        if report['proposal']['point']['variables'] != leaf['variables']-best['variable_gain']:
            raise ValueError('joint counter exchange did not achieve its claimed physical variable gain')
        report['status'] = 'verified_joint_binary_count_prototype_NEEDS_PORTABLE_certificate'
    else:
        report['status'] = ('exact_THIS_costed_single_pair_bank_has_no_variable_gain' if report['complete_declared_bank']
                           else 'bounded_costed_counter_exchange_unresolved_NOT_infeasibility')
    report.update(seconds=time.monotonic()-started, search_seconds=time.monotonic()-search_started)
    atomic_json(output, report)
    print('COSTED_COUNTER_EXCHANGE', modulus, report['status'], 'cells', result['cells_processed'],
          'cosets', result['cosets'], 'labels', result['distinct_cost_labels'], 'gain', result['best_variable_gain'],
          'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--modulus', type=int, required=True)
    p.add_argument('--output', type=Path, required=True); a = p.parse_args(); run(a.output.resolve(), a.modulus)

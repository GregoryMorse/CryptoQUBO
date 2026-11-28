"""Try to compile recovered count forms using existing typed Boolean ports.

Exact form decomposition is a sufficient adapter to the ordinary portable
lift proof. Failure only means this finite wire bank does not decompose
the form; it does not invalidate the independently verified count range.
"""
from itertools import combinations_with_replacement
from pathlib import Path
import argparse
import copy
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.affine_count_circuit import expression, literal
from compiler.majority_polarity_ports import orbit_wires
from compiler.affine_port_dyadic_lift import construct
from compiler.affine_port_lift_certificate import attach
from compiler.certified_cell_gauge import best_zero_word_gauge
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, verify_shared_leaf_certificate, metrics


def tuple_form(port, width):
    row = [port['constant'], *([0]*width)]
    for i, value in port['terms']:
        row[i+1] += value
    return tuple(row)


def decompose(forms, available, width):
    pool = {tuple_form(p, width): p for p in (expression(0), expression(1))}
    for port in available:
        for phase in (0, 1):
            form = literal(port['form'], phase)
            pool.setdefault(tuple_form(form, width), form)
    items = list(pool.items())
    pair = {}
    for (a, pa), (b, pb) in combinations_with_replacement(items, 2):
        pair.setdefault(tuple(x+y for x, y in zip(a, b)), (pa, pb))
    result = []
    for raw in forms:
        target = tuple(raw)
        if target in pair:
            result.append(list(pair[target]))
            continue
        found = None
        for a, pa in items:
            difference = tuple(x-y for x, y in zip(target, a))
            if difference in pair:
                found = [pa, *pair[difference]]
                break
        result.append(found)
    return result, dict(Boolean_literal_forms=len(pool), unique_pair_forms=len(pair))


def run(output):
    if output.exists():
        raise ValueError('fresh count gain compilation receipt required')
    started = time.monotonic()
    source = ROOT/'research_results/compact_campaign_20261001/round2014/ranges.json'
    report = json.loads(source.read_bytes())
    winner = report['winner']
    if winner is None:
        raise ValueError('exact whole-care count winner required')
    if sha(SHARED_CATALOG) != '197907a8f71708d65b49a92f5d44e6ac46a58a2101911fdf7f423794ec10bc79':
        raise ValueError('reviewed pre-gain catalog changed')
    published = next(p for p in json.loads(SHARED_CATALOG.read_bytes())['entries'] if p['modulus'] == 16384)
    payload = published['affine_port_lift']
    parent = payload['parent']
    proof = verify_shared_leaf_certificate(parent)
    parent['verification'] = proof
    words = proof['all_zero_words']
    n = parent['variables']
    B = ((np.asarray(words, dtype=np.uint64)[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    for form in winner['integer_forms']:
        S = form[0]+B@np.asarray(form[1:], dtype=np.int64)
        if np.any((S < 0) | (S > 3)):
            raise ValueError('recovered integer count lost full-care range')
    base, extra, bank = orbit_wires(parent, words)
    parts, profile = decompose(winner['integer_forms'], [*base, *extra], n)
    result = dict(status='general_count_forms_need_new_typed_proof', source_sha256=sha(source),
        source_catalog_sha256=sha(SHARED_CATALOG), wire_bank=bank, decomposition_profile=profile,
        decompositions=parts, candidate=None, public_catalog_mutated=False, uniform_linear_compiler_proved=False)
    phase = [a ^ b for a, b in zip(payload['phase'], winner['affine_phase'])]
    if all(p is not None for p in parts):
        cells = [copy.deepcopy(c) for j, c in enumerate(payload['cells']) if j not in winner['selected']]
        cells.extend(dict(inputs=p, phase=0) for p in parts)
        point = attach(parent, construct(parent, cells, phase))
        status = 'exact35_port_existing_typed_count_lift_verified'
    else:
        from compiler.general_count_dyadic_lift import construct as construct_general, attach as attach_general
        forms = []
        for j, cell in enumerate(payload['cells']):
            if j in winner['selected']:
                continue
            form = np.zeros(n+1, dtype=np.int64)
            for k, p in enumerate(cell['inputs']):
                p = literal(p, cell['phase'] >> k & 1)
                form[0] += p['constant']
                for i, value in p['terms']:
                    form[i+1] += value
            forms.append(list(map(int, form)))
        forms.extend(winner['integer_forms'])
        point = attach_general(parent, construct_general(parent, forms, phase))
        status = 'exact35_port_general_integer_count_lift_verified'
    point['verification'] = verify_shared_leaf_certificate(point)
    point['metrics'] = metrics(point)
    if point['variables'] != 35 or point['auxiliary_bits'] or point['verification']['unit_pairs'] != 8192:
        raise ValueError('expected complete35-port lift changed')
    point, gauge = best_zero_word_gauge(point)
    result.update(status=status, candidate=point, zero_gauge=gauge)
    result['seconds'] = time.monotonic()-started
    atomic_json(output, result)
    print('COMPILED_COUNT_GAIN', result['status'], None if result['candidate'] is None else result['candidate']['metrics'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output)

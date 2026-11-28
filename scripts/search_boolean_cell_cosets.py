"""All AND2/MAJ3 cell pairs over a verified affine Boolean-wire bank.

One old-span coset table replaces pairwise2^35 mask-difference searches.
Only this finite wire/cell bank is exhaustive. No general QUBO lower bound.
"""
from pathlib import Path
from itertools import combinations
import argparse
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.count_cell_cosets import best_pair
from compiler.count_retirement_geometry import prepare
from compiler.integer_count_range import prepare as range_prepare, verify
from compiler.zero_chart_dyadic_lift import chart
from compiler.majority_polarity_ports import orbit_wires
from compiler.two_count_clique_linearization import pair_rows, cross_columns, clique
from compiler.certified_cell_gauge import gauged_lift
from scripts.transfer_next_count_templates import scored_candidate
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    verify_shared_leaf_certificate, inverse_leaf_fingerprint, metrics)


def run(output, *, current_labels=None):
    expected = ('1856cbdca2cdaaf5b27324844490971a95474e66f4326c5d06958b4ab53467d0'
                if current_labels is not None else
                '3eb6a6d32e68259d9b78fe456e6d78712c0d0e68d4fbe021c5db5a7ac5632462')
    if output.exists() or sha(SHARED_CATALOG) != expected:
        raise ValueError('fresh reviewed Boolean-cell coset search required')
    started = time.monotonic()
    leaf = compile_shared_inverse_leaf(32768)
    parent = leaf['affine_port_lift']['parent']
    parent['verification'] = verify_shared_leaf_certificate(parent)
    words, physical, carry = chart(parent)
    words = np.asarray(words, dtype=np.uint64)
    n = parent['variables']
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    g = prepare(B, leaf['affine_port_lift']['forms'])
    affine = g['affine']
    range_problem = range_prepare(B)
    full_q = [affine.reduce(physical[i] & physical[j])[0] for i, j in combinations(range(n), 2)]
    space = BinarySpan(full_q)
    pivots = sorted(space.basis)
    def compact(v):
        return sum((v >> p & 1) << i for i, p in enumerate(pivots))
    if [compact(v) for v in full_q] != g['quadratic']:
        raise ValueError('independent quadratic quotient projections disagree')
    rows = pair_rows(g['quadratic'], n)
    available, added, audit = orbit_wires(parent, list(map(int, words)))
    wires = {}
    def add_wire(form, origin):
        if len(form) != n+1 or any(type(v) is not int for v in form) or sum(map(abs, form)) >= 2**20:
            raise ValueError('bounded aligned exact Boolean wire required')
        values = A@np.asarray(form, dtype=np.int64)
        if np.any((values != 0) & (values != 1)):
            raise ValueError('a candidate wire is not Boolean on the full actual parent chart')
        mask = sum((a & 1) << i for i, a in enumerate(form[1:]))
        if clique(rows, mask):
            raise ValueError('Boolean readout has a nonzero quadratic clique class')
        if mask:
            wires.setdefault(mask, dict(form=form, truth=bit_column(values), origin=origin))
    for port in (*available, *added):
        form = [port['form']['constant']]+[0]*n
        for i, a in port['form']['terms']:
            form[i+1] += a
        add_wire(form, port['name'])
    source_hashes = {}
    for name in ('round2058/decompositions.json', 'round2068/decompositions.json'):
        path = ROOT/'research_results/compact_campaign_20261001'/name
        source_hashes[name] = sha(path)
        for case in json.loads(path.read_bytes())['cases']:
            if case['modulus'] == 32768 and case['result']['forms'] is not None:
                for form in case['result']['forms']:
                    add_wire(form, name+':count'+str(case['index']))
    if current_labels is not None:
        allowed = ROOT/'research_results/compact_campaign_20261001/round2084/majority_labels.json'
        if current_labels.resolve() != allowed.resolve():
            raise ValueError('only the reviewed finite joint-label campaign is accepted')
        labels = json.loads(current_labels.read_bytes())
        if (labels['status'] != 'finite_label_free_majority_count_synthesis_finished'
                or labels['source_catalog_sha256'] != expected
                or labels['parent_fingerprint'] != inverse_leaf_fingerprint(parent)
                or len(labels['cases']) != 14):
            raise ValueError('joint-label enrichment has a different or incomplete source chart')
        source_hashes['round2084/majority_labels.json'] = sha(current_labels)
        for case in labels['cases']:
            result = case['result']
            if result['forms'] is None:
                continue
            forms = result['forms']
            count = list(map(int, np.asarray(forms, dtype=np.int64).sum(axis=0)))
            if count != result['count_form'] or len(forms) != 3:
                raise ValueError('joint-label Boolean sum changed')
            if not verify(range_problem, tuple(result['specified_coefficient_parity'][1:]), count):
                raise ValueError('joint-label count does not pass complete range/parity replay')
            for form in forms:
                add_wire(form, 'joint_label:count'+str(case['count_index']))
    masks, wire_data = list(wires), list(wires.values())
    limit = 150 if current_labels is not None else 128
    if len(masks) > limit:
        raise ValueError('reviewed finite cell-bank wire limit exceeded')
    cross = [cross_columns(rows, mask) for mask in masks]
    pair_codes = [[0]*len(masks) for _ in masks]
    pair_controls = 0
    for i, j in combinations(range(len(masks)), 2):
        value = 0
        for k in range(n):
            if masks[j] >> k & 1:
                value ^= cross[i][k]
        direct = compact(affine.reduce(wire_data[i]['truth'] & wire_data[j]['truth'])[0])
        if value != direct:
            raise ValueError('polarized product class differs from full-care truth replay')
        pair_codes[i][j] = pair_codes[j][i] = value
        pair_controls += 1
    bank_source = ROOT/'research_results/compact_campaign_20261001/round2074/bank.json'
    bank = json.loads(bank_source.read_bytes())
    old_bank_approved = (current_labels is not None and sha(bank_source) ==
        'aa1ccbba47d9dd7db6086155ee65f094b6b85646daf582ecd6d9ec21b3bc611a')
    if ((bank['source_catalog_sha256'] != sha(SHARED_CATALOG) and not old_bank_approved)
            or bank['parent_fingerprint'] != inverse_leaf_fingerprint(parent)):
        raise ValueError('recovered generic count bank has a different source parent')
    known = []
    for group in bank['class_pools']:
        form = min(group['forms'], key=lambda f: (max(map(abs, f)), sum(map(abs, f)), f))
        if not verify(range_problem, tuple(v & 1 for v in form[1:]), form):
            raise ValueError('pooled generic count failed actual-parent range replay')
        code = compact(affine.reduce(bit_column((A@np.asarray(form, dtype=np.int64))//2))[0])
        known.append(dict(form=form, code=code))
    primitive_old_classes = set()
    old_by_code = {code: i for i, code in enumerate(g['old'])}
    def cells():
        for i, item in enumerate(known):
            yield item['code'], ['known', i]
        for i, j in combinations(range(len(masks)), 2):
            code = pair_codes[i][j]
            if code in old_by_code:
                primitive_old_classes.add(old_by_code[code])
            yield code, ['AND2', i, j]
        for i, j, k in combinations(range(len(masks)), 3):
            code = pair_codes[i][j] ^ pair_codes[i][k] ^ pair_codes[j][k]
            if code in old_by_code:
                primitive_old_classes.add(old_by_code[code])
            yield code, ['MAJ3', i, j, k]
    result = best_pair(g['old'], cells(), maximum_cells=600000 if current_labels is not None else 400000)
    if result['complete_declared_iterator'] and not {0, 2, 3, 4, 5, 6} <= primitive_old_classes:
        raise ValueError('primitive cell bank missed independently known same-class three-wire controls')
    report = dict(status='finite_Boolean_cell_coset_pair_search_finished', source_catalog_sha256=sha(SHARED_CATALOG),
        source_files_sha256=source_hashes, known_bank_sha256=sha(bank_source),
        parent_fingerprint=inverse_leaf_fingerprint(parent), parent_variables=n, complete_parent_rows=len(B),
        wire_audit=audit, Boolean_wires=len(masks), all_pair_products_independently_replayed=pair_controls,
        wires=[dict(mask=mask, form=item['form'], origin=item['origin']) for mask, item in zip(masks, wire_data)],
        known_generic_count_classes=len(known), coset_search=result, candidate=None,
        old_classes_with_primitive_AND2_or_MAJ3_representation=sorted(primitive_old_classes),
        scope='All pairs in THIS AND2/MAJ3 verified-wire bank plus recovered generic counts;NOT all nonlinear cells or QUBOs.',
        catalog_mutated=False, uniform_linear_compiler_proved=False)
    if result['best'] is not None:
        forms = []
        for spec in result['best']['cells']:
            if spec[0] == 'known':
                form = known[spec[1]]['form']
            else:
                form = [sum(wire_data[i]['form'][j] for i in spec[1:]) for j in range(n+1)]
            forms.append(form)
        selected = result['best']['selected']
        forms = [f for i, f in enumerate(leaf['affine_port_lift']['forms']) if i not in selected]+forms
        point, gauge, rank = scored_candidate(parent, words, A, affine, carry, forms)
        point = gauged_lift(point, gauge)
        point['verification'] = verify_shared_leaf_certificate(point)
        point['metrics'] = metrics(point)
        if point['variables'] != leaf['variables']-len(selected)+2 or point['verification']['unit_pairs'] != 16384:
            raise ValueError('coset-selected replacement failed complete typed arithmetic replay')
        report.update(candidate=point, best_replayed_rank=list(rank))
    report['seconds'] = time.monotonic()-started
    atomic_json(output, report)
    print('BOOLEAN_CELL_COSETS', len(masks), result['cells_processed'], result['distinct_cell_classes'],
          'retired', result['best_retired_count'], 'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--current-labels', type=Path)
    args = p.parse_args()
    run(args.output, current_labels=args.current_labels)

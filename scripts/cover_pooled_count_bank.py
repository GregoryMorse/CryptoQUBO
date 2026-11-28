"""Pool ALL recovered same-parent counts;exactly test every<=6-cell cover."""
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.count_bank_cover import minimum_up_to_six
from compiler.integer_count_range import prepare, verify
from compiler.zero_chart_dyadic_lift import chart
from compiler.certified_cell_gauge import gauged_lift
from scripts.transfer_next_count_templates import cell_form, scored_candidate
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    verify_shared_leaf_certificate, inverse_leaf_fingerprint, metrics, shared_leaf_rank)


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != '3eb6a6d32e68259d9b78fe456e6d78712c0d0e68d4fbe021c5db5a7ac5632462':
        raise ValueError('fresh reviewed finite count-bank source required')
    started = time.monotonic()
    baseline = compile_shared_inverse_leaf(32768)
    parent = baseline['affine_port_lift']['parent']
    parent['verification'] = verify_shared_leaf_certificate(parent)
    words, columns, carry = chart(parent)
    words = np.asarray(words, dtype=np.uint64)
    n = parent['variables']
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    affine = BinarySpan(((1 << len(B))-1, *columns))
    target = affine.reduce(carry)[0]
    if not target:
        raise ValueError('reviewed next-carry target unexpectedly became affine')
    problem = prepare(B)
    groups, source_hashes = {}, {}
    zero_class_forms = 0
    def add(form, origin):
        nonlocal zero_class_forms
        if len(form) != n+1 or any(type(v) is not int for v in form):
            raise ValueError('same-parent exact form alignment required')
        parity = tuple(v & 1 for v in form[1:])
        if not verify(problem, parity, form):
            raise ValueError('pooled source count is not valid on the complete ACTUAL parent care')
        syndrome = affine.reduce(bit_column((A@np.asarray(form, dtype=np.int64))//2))[0]
        if not syndrome:
            zero_class_forms += 1
            return
        group = groups.setdefault(syndrome, {})
        group.setdefault(tuple(form), []).append(origin)
    for j, form in enumerate(baseline['affine_port_lift']['forms']):
        add(form, 'current:'+str(j))
    for name in ('round2044/recovered.json', 'round2046/portfolio.json', 'round2064/labels.json'):
        path = ROOT/'research_results/compact_campaign_20261001'/name
        source_hashes[name] = sha(path)
        saved = json.loads(path.read_bytes())
        for j, row in enumerate(saved['records']):
            if row['result']['form'] is not None:
                add(row['result']['form'], name+':'+str(j))
    catalog = json.loads(SHARED_CATALOG.read_bytes())
    teacher = next(p for p in catalog['coefficient_frontier_variants']
                   if p['modulus'] == 32768 and p['variables'] == 44)
    old_payload = teacher['affine_port_lift']['parent']['affine_port_lift']
    new_payload = parent['affine_port_lift']
    if inverse_leaf_fingerprint(old_payload['parent']) != inverse_leaf_fingerprint(new_payload['parent']):
        raise ValueError('old base-count pool has no matching raw common ancestor')
    base = old_payload['parent']['variables']
    gauge = new_payload.get('coordinate_complement', 0)
    for j, cell in enumerate(old_payload['cells']):
        raw = cell_form(cell, base)
        form = [raw[0]+sum(v*(gauge >> i & 1) for i, v in enumerate(raw[1:]))]
        form += [v*(1-2*(gauge >> i & 1)) for i, v in enumerate(raw[1:])]
        form += [0]*(n-base)
        add(form, 'common_base_count:'+str(j))
    full_classes = list(groups)
    if not 1 <= len(full_classes) <= 64:
        raise ValueError('reviewed64-class complete meet-in-middle bound exceeded')
    span = BinarySpan((*full_classes, target))
    pivots = sorted(span.basis)
    def compact(value):
        return sum((value >> p & 1) << i for i, p in enumerate(pivots))
    if len(BinarySpan(tuple(compact(v[0]) for v in span.basis.values())).basis) != len(pivots):
        raise ValueError('finite-bank syndrome projection is not injective')
    compact_columns, compact_target = [compact(v) for v in full_classes], compact(target)
    upper = []
    for form in baseline['affine_port_lift']['forms']:
        syndrome = affine.reduce(bit_column((A@np.asarray(form, dtype=np.int64))//2))[0]
        upper.append(full_classes.index(syndrome))
    value = 0
    for index in upper:
        value ^= compact_columns[index]
    if value != compact_target or len(set(upper)) != 7:
        raise ValueError('known seven-cell source does not replay in the pooled bank')
    cover = minimum_up_to_six(compact_columns, compact_target)
    report = dict(status='finite_pooled_count_bank_cover_finished', source_catalog_sha256=sha(SHARED_CATALOG),
        source_files_sha256=source_hashes, parent_fingerprint=inverse_leaf_fingerprint(parent),
        complete_parent_rows=len(B), parent_variables=n, nonzero_classes=len(groups),
        range_verified_distinct_forms=sum(map(len, groups.values())), zero_class_forms_ignored=zero_class_forms,
        compact_columns=compact_columns, compact_target=compact_target, compact_dimension=len(pivots),
        class_pools=[dict(forms=[list(f) for f in group], origins=list(group.values())) for group in groups.values()],
        known_upper7_indices=upper, cover=cover, candidate=None, catalog_mutated=False,
        uniform_linear_compiler_proved=False)
    if cover['selected'] is None:
        report['minimum_count_in_THIS_verified_bank'] = 7
        report['scope'] = 'Exact THIS finite-bank minimum7;NOT general six-count/QUBO infeasibility.'
    else:
        report['minimum_count_in_THIS_verified_bank'] = len(cover['selected'])
        forms = []
        for index in cover['selected']:
            group = list(groups[full_classes[index]])
            form = min(group, key=lambda f: (max(map(abs, f)), sum(map(abs, f)), f))
            forms.append(list(form))
        point, gauge, rank = scored_candidate(parent, words, A, affine, carry, forms)
        point = gauged_lift(point, gauge)
        point['verification'] = verify_shared_leaf_certificate(point)
        point['metrics'] = metrics(point)
        if point['variables'] != n+len(forms)+1 or point['verification']['unit_pairs'] != 16384:
            raise ValueError('pooled smaller cover failed whole typed arithmetic replay')
        report.update(candidate=point, best_replayed_rank=list(rank),
                      strict_catalog_improvement=shared_leaf_rank(point) < shared_leaf_rank(baseline))
    report['seconds'] = time.monotonic()-started
    atomic_json(output, report)
    print('POOLED_COUNT_BANK', len(groups), 'min', report['minimum_count_in_THIS_verified_bank'],
          'candidate', None if report['candidate'] is None else (point['variables'], point['metrics']),
          'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output)

"""Two primitive count cells plus one recovered count,retiring4+ old states."""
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
from compiler.three_cell_cosets import best_three
from compiler.count_retirement_geometry import prepare
from compiler.integer_count_range import prepare as range_prepare, verify
from compiler.zero_chart_dyadic_lift import chart
from compiler.two_count_clique_linearization import pair_rows, cross_columns, clique
from compiler.certified_cell_gauge import gauged_lift
from scripts.transfer_next_count_templates import scored_candidate
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    verify_shared_leaf_certificate, inverse_leaf_fingerprint, metrics)


def run(output):
    expected = 'd9d876093f39b856e520ebd5c5416789ce2351b942a23b83a45e12defbfcd796'
    base = ROOT/'research_results/compact_campaign_20261001'
    sources = ((base/'round2086/cosets.json', '1a5ccb42e79b6cb46f07cb8cac9bf00d3f2e2aa2493a0a8a3bcd9a7e700193ac'),
               (base/'round2074/bank.json', 'aa1ccbba47d9dd7db6086155ee65f094b6b85646daf582ecd6d9ec21b3bc611a'))
    if output.exists() or sha(SHARED_CATALOG) != expected or any(sha(p) != h for p, h in sources):
        raise ValueError('fresh exact post-readout catalog and pinned finite banks required')
    started = time.monotonic()
    leaf = compile_shared_inverse_leaf(32768)
    parent = copy.deepcopy(leaf['affine_port_lift']['parent'])
    parent['verification'] = verify_shared_leaf_certificate(parent)
    zeros, physical, carry = chart(parent)
    words = np.asarray(zeros, dtype=np.uint64)
    n = parent['variables']
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    g = prepare(B, leaf['affine_port_lift']['forms'])
    affine, A = g['affine'], g['A']
    problem = range_prepare(B)
    full_q = [affine.reduce(physical[i] & physical[j])[0] for i, j in combinations(range(n), 2)]
    space = BinarySpan(full_q)
    pivots = sorted(space.basis)
    def compact(value):
        return sum((value >> p & 1) << i for i, p in enumerate(pivots))
    if [compact(v) for v in full_q] != g['quadratic']:
        raise ValueError('complete quadratic quotient projection changed')
    wires_source, bank_source = (json.loads(p.read_bytes()) for p, _ in sources)
    if any(p['parent_fingerprint'] != inverse_leaf_fingerprint(parent) for p in (wires_source, bank_source)):
        raise ValueError('one of the historical banks has a different complete arithmetic parent')
    wires = wires_source['wires']
    if len(wires) != 141:
        raise ValueError('exact reviewed141-wire source required')
    rows = pair_rows(g['quadratic'], n)
    truths, masks = [], []
    for wire in wires:
        form, mask = wire['form'], wire['mask']
        if len(form) != n+1 or any(type(v) is not int for v in form) or sum(map(abs, form)) >= 2**20:
            raise ValueError('bounded aligned exact wire form required')
        if sum((v & 1) << i for i, v in enumerate(form[1:])) != mask or clique(rows, mask):
            raise ValueError('Boolean wire has a wrong parity label or quadratic class')
        values = A@np.asarray(form, dtype=np.int64)
        if np.any((values != 0) & (values != 1)):
            raise ValueError('wire failed complete actual-care Boolean replay')
        truths.append(bit_column(values))
        masks.append(mask)
    pair_codes = [[0]*len(wires) for _ in wires]
    cross = [cross_columns(rows, mask) for mask in masks]
    for i, j in combinations(range(len(wires)), 2):
        value = 0
        for k in range(n):
            if masks[j] >> k & 1:
                value ^= cross[i][k]
        if value != compact(affine.reduce(truths[i] & truths[j])[0]):
            raise ValueError('cell product linearization failed full-care truth replay')
        pair_codes[i][j] = pair_codes[j][i] = value
    known = []
    for group in bank_source['class_pools']:
        form = min(group['forms'], key=lambda f: (max(map(abs, f)), sum(map(abs, f)), f))
        if not verify(problem, tuple(v & 1 for v in form[1:]), form):
            raise ValueError('designated count failed complete range replay')
        code = compact(affine.reduce(bit_column((A@np.asarray(form, dtype=np.int64))//2))[0])
        known.append(dict(form=form, code=code))
    if len(known) != 28 or len({item['code'] for item in known}) != 28:
        raise ValueError('exact28-class designated count bank required')
    def cells():
        for i, item in enumerate(known):
            yield item['code'], ['known', i]
        for i, j in combinations(range(len(wires)), 2):
            yield pair_codes[i][j], ['AND2', i, j]
        for i, j, k in combinations(range(len(wires)), 3):
            yield pair_codes[i][j] ^ pair_codes[i][k] ^ pair_codes[j][k], ['MAJ3', i, j, k]
    result = best_three(g['old'], [(item['code'], ['known', i]) for i, item in enumerate(known)], cells())
    report = dict(status='finite_three_count_collective_exchange_finished', source_catalog_sha256=sha(SHARED_CATALOG),
        source_hashes={p.relative_to(ROOT).as_posix(): h for p, h in sources},
        parent_fingerprint=inverse_leaf_fingerprint(parent), parent_variables=n, complete_parent_rows=len(B),
        quadratic_quotient_dimension=len(pivots), verified_Boolean_wires=len(wires),
        verified_designated_third_classes=len(known), triple_search=result, candidate=None,
        scope='All two-cell choices from THIS141-wireAND2/MAJ3 bank plus recovered counts,and ONE designated third from THIS28-class count bank,if iterator completed. Not all triples or all QUBOs.',
        catalog_mutated=False, uniform_linear_compiler_proved=False)
    if result['best'] is not None:
        replacement = []
        for description in result['best']['cells']:
            if description[0] == 'known':
                form = known[description[1]]['form']
            else:
                form = [sum(wires[i]['form'][j] for i in description[1:]) for j in range(n+1)]
            if not verify(problem, tuple(v & 1 for v in form[1:]), form):
                raise ValueError('three-cell replacement lost its exact range')
            replacement.append(form)
        selected = result['best']['selected']
        forms = [f for i, f in enumerate(leaf['affine_port_lift']['forms']) if i not in selected]+replacement
        point, gauge, rank = scored_candidate(parent, words, A, affine, carry, forms)
        point = gauged_lift(point, gauge)
        point['verification'] = verify_shared_leaf_certificate(point)
        point['metrics'] = metrics(point)
        if (point['variables'] != leaf['variables']-len(selected)+3
                or point['verification']['unit_pairs'] != 16384 or point['verification']['invalid_semantic_gap'] != 1):
            raise ValueError('three-cell winner failed complete typed arithmetic/gap replay')
        report.update(candidate=point, candidate_rank=list(rank))
    report['seconds'] = time.monotonic()-started
    atomic_json(output, report)
    print('THREE_COUNT_EXCHANGE', result['cells_processed'], result['pair_comparisons'],
        'retired', result['best_retired_count'], 'complete', result['complete_declared_iterator'],
        None if report['candidate'] is None else (point['variables'], point['metrics']),
        'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output)

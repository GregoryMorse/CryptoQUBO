"""Look ahead from ALL12 recovered35-port parents,not just the Q-best one.

Use common29-port count PARITIES and the union of all parent phases as a
finite hypothesis bank. Solve minimum<=6 covers BEFORE integer range fits.
Never copy unavailable even-weight coordinates from another parent.
"""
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
from compiler.general_count_dyadic_lift import construct, attach
from compiler.count_bank_cover import minimum_up_to_six
from compiler.integer_count_range import prepare, verify
from compiler.lazy_binary_minor_range import solve as fit
from compiler.zero_chart_dyadic_lift import chart
from compiler.certified_cell_gauge import gauged_lift
from scripts.transfer_next_count_templates import cell_form, scored_candidate
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    verify_shared_leaf_certificate, inverse_leaf_fingerprint, shared_leaf_rank, metrics)


def run(output):
    directory = ROOT/'research_results/compact_campaign_20261001'
    sources = [('round2026/portfolio.json', 'e80006fe00e6a1bd78f036511ababbcf02a65a7f1f988fee4e484e70d1f67c8c'),
               ('round2014/ranges.json', '9c31c71f2d75513b8a492cb01b58b251fc4e8a9dde625166cae1286ea4bb89a7'),
               ('round2074/bank.json', 'aa1ccbba47d9dd7db6086155ee65f094b6b85646daf582ecd6d9ec21b3bc611a'),
               ('round2020/catalog_before_general_count/qubo_mod_n_eq_k_shared_decoders.json',
                '197907a8f71708d65b49a92f5d44e6ac46a58a2101911fdf7f423794ec10bc79')]
    if (output.exists() or sha(SHARED_CATALOG) != 'd9d876093f39b856e520ebd5c5416789ce2351b942a23b83a45e12defbfcd796'
            or any(sha(directory/name) != digest for name, digest in sources)):
        raise ValueError('fresh exact current catalog and archived parent-portfolio sources required')
    started = time.monotonic()
    saved = {name: json.loads((directory/name).read_bytes()) for name, _ in sources}
    catalog = json.loads(SHARED_CATALOG.read_bytes())
    # The retained44-port child's six-cell parent is NOT the source of
    # these12geometries. Use the exact archived parent used by2026.
    source_catalog = saved['round2020/catalog_before_general_count/qubo_mod_n_eq_k_shared_decoders.json']
    six = next(p for p in source_catalog['entries'] if p['modulus'] == 16384)
    original = six['affine_port_lift']
    base = copy.deepcopy(original['parent'])
    base['verification'] = verify_shared_leaf_certificate(base)
    zeros, columns, carry = chart(base)
    zeros = np.asarray(zeros, dtype=np.uint64)
    width = base['variables']
    if width != 29 or len(zeros) != 4096:
        raise ValueError('exact raw common29-port/4096-row source required')
    B = ((zeros[:, None] >> np.arange(width, dtype=np.uint64)) & 1).astype(np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    affine = BinarySpan(((1 << len(B))-1, *columns))
    source_forms = [cell_form(cell, width) for cell in original['cells']]
    known = {sum((v & 1) << i for i, v in enumerate(f[1:])): f for f in source_forms}
    for row in saved['round2014/ranges.json']['records']:
        if row['result']['form'] is not None:
            known[row['parity_mask']] = row['result']['form']
    for row in saved['round2026/portfolio.json']['additional_range_fits']:
        if row['result']['form'] is not None:
            known[row['mask']] = row['result']['form']
    parents = []
    for index, row in enumerate(saved['round2026/portfolio.json']['records']):
        forms = [f for j, f in enumerate(source_forms) if j not in row['selected']]+[known[m] for m in row['masks']]
        if len(forms) != 5 or any(np.any((A@np.asarray(f) < 0) | (A@np.asarray(f) > 3)) for f in forms):
            raise ValueError('archived five-root parent has an invalid common-care count')
        residual = carry ^ bit_column(sum(A@np.asarray(f)//2 for f in forms) % 2)
        remainder, phase = affine.reduce(residual)
        if remainder:
            raise ValueError('archived parent does not implement the common base carry')
        parent = attach(base, construct(base, forms, [phase >> j & 1 for j in range(width+1)]))
        parents.append(dict(index=index, parent=parent))
    if len(parents) != 12:
        raise ValueError('all12 archived parent geometries required')
    # Coefficient parities in the shared first29coordinates survive only
    # coordinate COMPLEMENTS. No permutations or nonlinear aliases used.
    masks, unavailable = set(), set()
    for group in saved['round2074/bank.json']['class_pools']:
        for form in group['forms']:
            mask = sum((v & 1) << i for i, v in enumerate(form[1:]))
            (unavailable if mask >> width else masks).add(mask)
    phase_masks = [sum((v & 1) << i for i, v in enumerate(p['parent']['affine_port_lift']['phase'][1:])) for p in parents]
    old_phase_mask = sum((v & 1) << i for i, v in enumerate(original['phase'][1:]))
    masks.update(phase_masks)
    masks.update(mask ^ old_phase_mask for mask in phase_masks)
    masks.add(old_phase_mask)
    masks.discard(0)
    masks = sorted(masks)
    if len(masks) > 64:
        raise ValueError('reviewed64-template lookahead bank exceeded')
    report = dict(status='all35_parent_count_lookahead_running', source_catalog_sha256=sha(SHARED_CATALOG),
        archived_sources_sha256=dict(sources), common_base_fingerprint=inverse_leaf_fingerprint(base),
        declared_parents=12, common_base_parity_templates=masks,
        unavailable_nonbase_masks_NOT_copied=sorted(unavailable),
        phase_template_union_across_all_parents=True, records=[], candidate=None,
        catalog_mutated=False, uniform_linear_compiler_proved=False)
    atomic_json(output, report)
    best = compile_shared_inverse_leaf(32768)
    for entry in parents:
        parent = entry['parent']
        parent['verification'] = verify_shared_leaf_certificate(parent)
        words, physical, raw_carry = chart(parent)
        words = np.asarray(words, dtype=np.uint64)
        n = parent['variables']
        bits = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
        matrix = np.column_stack((np.ones(len(bits), dtype=np.int64), bits))
        quotient = BinarySpan(((1 << len(bits))-1, *physical))
        target = quotient.reduce(raw_carry)[0]
        groups = {}
        for mask in masks:
            values = bits[:, :width]@np.asarray([mask >> j & 1 for j in range(width)], dtype=np.int64)
            code = quotient.reduce(bit_column((values//2) % 2))[0]
            if code:
                groups.setdefault(code, []).append(mask)
        classes = list(groups)
        space = BinarySpan((*classes, target))
        pivots = sorted(space.basis)
        compact = lambda value: sum((value >> p & 1) << i for i, p in enumerate(pivots))
        cover = minimum_up_to_six([compact(v) for v in classes], compact(target))
        row = dict(parent_index=entry['index'], parent_fingerprint=inverse_leaf_fingerprint(parent),
            parent_phase=parent['affine_port_lift']['phase'], parent_variables=n, complete_parent_rows=len(bits),
            nonzero_template_classes=len(classes), template_span_dimension=len(pivots), cover=cover,
            range_records=[], candidate=None)
        if cover['selected'] is not None:
            problem = prepare(bits)
            forms = []
            for class_index in cover['selected']:
                fitted = None
                for mask in groups[classes[class_index]]:
                    result = fit(problem, tuple(mask >> j & 1 for j in range(n)), seconds=3)
                    row['range_records'].append(dict(mask=mask, result=result))
                    if result['form'] is not None:
                        fitted = result['form']
                        if not verify(problem, tuple(mask >> j & 1 for j in range(n)), fitted):
                            raise ValueError('lookahead count failed complete new-parent range replay')
                        break
                if fitted is None:
                    break
                forms.append(fitted)
            if len(forms) == len(cover['selected']):
                point, gauge, rank = scored_candidate(parent, words, matrix, quotient, raw_carry, forms)
                point = gauged_lift(point, gauge)
                point['verification'] = verify_shared_leaf_certificate(point)
                point['metrics'] = metrics(point)
                if point['variables'] > 42 or point['verification']['unit_pairs'] != 16384:
                    raise ValueError('lookahead winner failed full child arithmetic replay')
                row['candidate'] = point
                if shared_leaf_rank(point) < shared_leaf_rank(best):
                    best = point
                    report['candidate'] = point
        report['records'].append(row)
        atomic_json(output, report)
        print('ALL_PARENT_LOOKAHEAD', entry['index'], 'classes', len(classes), 'cover', cover['selected'],
            'candidate', None if row['candidate'] is None else (point['variables'], point['metrics']), flush=True)
    report.update(status='finite_all35_parent_count_lookahead_finished', seconds=time.monotonic()-started,
        all_declared_parents_tested=len(report['records']) == 12)
    atomic_json(output, report)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output)

"""Recover the exact count labels of the new alternate-parent carry seeds.

Rebuild the full parent chart, not saved truth tables. Lazy SAT range checks
are followed by independent integer replay and the whole typed leaf proof.
"""
from pathlib import Path
import argparse
import copy
import hashlib
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.zero_chart_dyadic_lift import chart
from compiler.integer_count_range import prepare, verify
from compiler.lazy_binary_minor_range import solve
from compiler.certified_cell_gauge import gauged_lift
from scripts.transfer_next_count_templates import cell_form, scored_candidate
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, inverse_leaf_fingerprint,
    verify_shared_leaf_certificate, shared_leaf_rank, metrics)


def run(output, seconds, portfolio=False):
    if output.exists() or not 20 <= seconds <= 180 or sha(SHARED_CATALOG) != 'e5f6e5c91350db9b8ab075b49a93d95d3ce62bfaa2c5a1ce44482c2278865f3d':
        raise ValueError('fresh source-scoped range recovery required')
    started = time.monotonic()
    source = ROOT/'research_results/compact_campaign_20261001/round2042/alternate.json'
    saved = json.loads(source.read_bytes())
    early = json.loads((ROOT/'research_results/compact_campaign_20261001/round2032/retirements.json').read_bytes())
    parent = copy.deepcopy(next(r for r in early['records'] if r['label'] == 'original6')['candidate'])
    verify_shared_leaf_certificate(parent)
    if inverse_leaf_fingerprint(parent) != saved['parent_fingerprint']:
        raise ValueError('conditional seeds refer to a different physical parent')
    n = parent['variables']
    words, columns, carry = chart(parent)
    words = np.asarray(words, dtype=np.uint64)
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    affine = BinarySpan(((1 << len(B))-1, *columns))
    problem = prepare(B)
    catalog = json.loads(SHARED_CATALOG.read_bytes())
    baseline = next(p for p in catalog['entries'] if p['modulus'] == 32768)
    old_payload = baseline['affine_port_lift']['parent']['affine_port_lift']
    payload = parent['affine_port_lift']
    base = payload['parent']['variables']
    gauge = payload.get('coordinate_complement', 0)
    memo = {}
    for cell in old_payload['cells']:
        raw = cell_form(cell, base)
        form = [raw[0]+sum(v*(gauge >> i & 1) for i, v in enumerate(raw[1:]))]
        form += [v*(1-2*(gauge >> i & 1)) for i, v in enumerate(raw[1:])]
        form += [0]*(n-base)
        mask = sum((v & 1) << i for i, v in enumerate(form[1:]))
        if not verify(problem, tuple(mask >> i & 1 for i in range(n)), form):
            raise ValueError('known template failed full current-parent range replay')
        memo[mask] = dict(status='existing_verified_count', form=form)
    report = dict(status='conditional_range_recovery_running', source=source.relative_to(ROOT).as_posix(),
        source_sha256=sha(source), parent_fingerprint=inverse_leaf_fingerprint(parent),
        parent_variables=n, care_rows=len(B), records=[], evaluated_seeds=[], candidate=None,
        catalog_mutated=False, uniform_linear_compiler_proved=False)
    if portfolio:
        warm_source = ROOT/'research_results/compact_campaign_20261001/round2044/recovered.json'
        warm = json.loads(warm_source.read_bytes())
        if warm['parent_fingerprint'] != inverse_leaf_fingerprint(parent):
            raise ValueError('warm count labels belong to a different parent')
        for row in warm['records']:
            mask, result = row['mask'], row['result']
            if result['form'] is not None:
                if not verify(problem, tuple(mask >> i & 1 for i in range(n)), result['form']):
                    raise ValueError('warm count label failed complete-care replay')
                memo[mask] = copy.deepcopy(result)
        report.update(warm_label_source=warm_source.relative_to(ROOT).as_posix(), warm_label_sha256=sha(warm_source))
    atomic_json(output, report)
    search_started = time.monotonic()
    best_rank = None
    for seed in saved['two_count_augmentation']['seeds']:
        if time.monotonic()-search_started >= seconds:
            break
        masks = [*seed['new_masks'], *seed['selected_known_masks']]
        forms = []
        for mask in masks:
            if mask not in memo:
                left = seconds-(time.monotonic()-search_started)
                if left < .2:
                    break
                result = solve(problem, tuple(mask >> i & 1 for i in range(n)), seconds=min(6, left))
                lines = result.pop('proof_lines', None)
                if lines is not None:
                    path = output.with_name(output.stem+'.mask'+str(mask)+'.drup')
                    path.write_text('\n'.join(lines)+'\n')
                    result.update(proof_file=path.name, proof_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
                memo[mask] = result
                report['records'].append(dict(mask=mask, result=result))
                atomic_json(output, report)
                print('COUNT_RANGE', mask, result['status'], result['seconds'], flush=True)
            result = memo[mask]
            if result['form'] is None:
                break
            if not verify(problem, tuple(mask >> i & 1 for i in range(n)), result['form']):
                raise ValueError('recovered count failed independent complete-care integer replay')
            forms.append(result['form'])
        report['evaluated_seeds'].append(dict(masks=masks, complete_forms=len(forms)))
        if len(forms) != len(masks):
            continue
        point, complement, rank = scored_candidate(parent, words, A, affine, carry, forms)
        report['evaluated_seeds'][-1].update(rank=list(rank), gauge=complement)
        if best_rank is None or rank < best_rank:
            report['candidate'] = gauged_lift(point, complement)
            best_rank = rank
        if not portfolio:
            break
    if report['candidate'] is not None:
        point = report['candidate']
        point['verification'] = verify_shared_leaf_certificate(point)
        point['metrics'] = metrics(point)
        if point['verification']['unit_pairs'] != 16384 or shared_leaf_rank(point) != best_rank:
            raise ValueError('whole conditional leaf failed typed arithmetic replay')
        report.update(candidate=point, strict_catalog_improvement=shared_leaf_rank(point) < shared_leaf_rank(baseline))
    report.update(status='finite_conditional_range_recovery_finished', seconds=time.monotonic()-started,
                  search_seconds=time.monotonic()-search_started)
    atomic_json(output, report)
    print('RECOVERED', None if report['candidate'] is None else report['candidate']['metrics'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=140)
    p.add_argument('--portfolio', action='store_true')
    args = p.parse_args()
    run(args.output, args.seconds, args.portfolio)

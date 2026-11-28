"""Enrich count coordinates using new verified free readouts,then test a cell."""
from pathlib import Path
from collections import Counter
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.current_cell_source import load, add_wires, EXPECTED
from compiler.count_coordinate_perturbation import perturb
from compiler.ambiguous_counter_majority import signature, blocks
from compiler.binary_counter_signature import signature as binary_signature, blocks as binary_blocks
from compiler.weighted_count_wire_completion import completion_context
from compiler.integer_count_range import prepare
from compiler.gated_affine_readout import geometry, fit
from compiler.binary_count_packets import coordinates_if_in_span
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint


def run(modulus, output, *, binary=False):
    if output.exists():
        raise ValueError('fresh coordinate-enrichment receipt required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < (9 if binary else 10)
            or any(int(s.get(k, 0)) for s in suites for k in ('errors', 'failures', 'skipped'))):
        raise ValueError('all10 coordinate/alias/native/geometry controls required')
    started = time.monotonic(); state = load(modulus); n = state['n']; fields = state['fields']; full = state['full']
    output_cost = 2 if binary else 3; minimum_retired = output_cost+1
    cell_signature = binary_signature if binary else signature
    source = ROOT/f'research_results/compact_campaign_20261001/round2152/bank{modulus}.json'
    saved = json.loads(source.read_bytes())
    if (saved['parent_fingerprint'] != inverse_leaf_fingerprint(state['parent'])
            or saved['source_fingerprint'] != inverse_leaf_fingerprint(state['leaf'])
            or saved['source_catalog_sha256'] != EXPECTED):
        raise ValueError('new free-readout bank uses another actual source')
    before = {w['form'] for w in state['wires']}
    add_wires(state, saved['result']['new_forms'], '2152_exact_new_readout')
    fresh = [w for w in state['wires'] if w['form'] not in before]
    physical = [dict(form=(0, *[int(i == j) for j in range(n)]), truth=state['physical'][i]) for i in range(n)]
    ctx = completion_context(prepare(state['B']), np.column_stack([v//2 for v in state['old_values']]))
    minor_mask = (1 << ctx['d'])-1
    seeds = sorted({sum((wire['truth'] >> r & 1) << j for j, r in enumerate(ctx['minor'])) ^ flip
                    for wire in state['wires'] for flip in (0, minor_mask)})
    canonical = lambda f: min(f, (3-f[0], *[-v for v in f[1:]]))
    known = {f['form'] for f in fields}; seen_counts = set(known); seen_totals = set(); census = Counter()
    report = dict(status='perturbed_count_coordinate_scout_running', modulus=modulus,
        source_catalog_sha256=EXPECTED, source_fingerprint=inverse_leaf_fingerprint(state['leaf']),
        parent_fingerprint=inverse_leaf_fingerprint(state['parent']), source_files_sha256=state['source_hashes'],
        enrichment_sha256=sha(source), fresh_free_readouts=len(fresh), full_parent_rows=len(state['B']),
        raw_substitutions=0, range_failures=0, new_count_coordinates=0, counter_cases=0,
        geometry_census={}, survivors=[], fit_attempts=0, witness=None, complete_neighborhood=False,
        catalog_mutated=False, uniform_linear_compiler_proved=False,
        binary_counter_only=binary, new_physical_output_cost=output_cost, minimum_retired_old=minimum_retired,
        scope='A+u-v:CURRENT count A,each NEW2152freeBoolean readout u,each physical v,both polarities and both difference signs. Combine each new count with each CURRENT count,then2/3counter->MAJ with ANY affineBoolean final readout. All3outputs charged. Literal forms,not just high-bit classes,deduplicated. Finite neighborhood,NOT all affine counts.')
    if binary:
        report['scope'] = ('A+u-v count-coordinate neighborhood paired with CURRENT counts,then '
            'P(A+B+w-2z1-4z2),ANY affineBooleanw. TWO outputs charged;3+old retirement. '
            'This is NOT the previous three-output2/3counter->MAJ test. '
            'All count forms retained for later targeted reuse;not all affine coordinates.')
    atomic_json(output, report); search_started = time.monotonic(); census_deadline = search_started+80
    deadline = search_started+120; stop = False
    for base_index in state['current']:
        base = fields[base_index]
        for u in fresh:
            for v in physical:
                for uf in (0, 1):
                    for vf in (0, 1):
                        uform = u['complement'] if uf else u['form']
                        vform = (1-v['form'][0], *[-a for a in v['form'][1:]]) if vf else v['form']
                        ut, vt = u['truth'] ^ (full if uf else 0), v['truth'] ^ (full if vf else 0)
                        for direction in (0, 1):
                            if time.monotonic() >= census_deadline or report['new_count_coordinates'] >= 16000:
                                stop = True; break
                            report['raw_substitutions'] += 1
                            first, second = (uform, vform) if not direction else (vform, uform)
                            w1, w2 = (ut, vt) if not direction else (vt, ut)
                            planes = perturb(base['low'], base['high'], w1, w2, full)
                            if planes is None:
                                report['range_failures'] += 1; continue
                            raw = tuple(a+b-c for a, b, c in zip(base['form'], first, second)); key = canonical(raw)
                            if key in seen_counts:
                                continue
                            seen_counts.add(key); report['new_count_coordinates'] += 1
                            low, high = planes
                            if key != raw:
                                low ^= full; high ^= full
                            for other_index in state['current']:
                                other = fields[other_index]
                                for flip in (0, 1):
                                    other_form = other['complement'] if flip else other['form']
                                    total = tuple(a+b for a, b in zip(key, other_form))
                                    reflected = (6-total[0], *[-a for a in total[1:]])
                                    total_key = min(total, reflected)
                                    if total_key in seen_totals:
                                        continue
                                    seen_totals.add(total_key); report['counter_cases'] += 1
                                    G, D = cell_signature(low, high, other['low'] ^ (full if flip else 0),
                                        other['high'] ^ (full if flip else 0), full)
                                    if total_key != total:
                                        G ^= D ^ (0 if binary else full)
                                    candidate = dict(total_form=list(total_key), new_count_form=list(key),
                                        provenance=dict(base_index=base_index, added_form=list(first), subtracted_form=list(second)))
                                    for constant in (0, 1):
                                        word = coordinates_if_in_span(state['span'].basis, G ^ (D if constant else 0))
                                        if word is not None and (word >> (n+1)).bit_count() >= minimum_retired:
                                            report['witness'] = dict(**candidate, wire_form=[constant]+[0]*n,
                                                selected=[a for a in range(len(state['old'])) if word >> (n+1+a) & 1],
                                                affine_delta=[word >> a & 1 for a in range(n+1)])
                                            stop = True; break
                                    if stop:
                                        break
                                    result = geometry(ctx, G, D, minimum_retired=minimum_retired); census[result['status']] += 1
                                    if result['status'] == 'exact_GF2_affine_space':
                                        report['survivors'].append(dict(**candidate, G=G, D=D, geometry=result))
                                if stop:
                                    break
                            if report['new_count_coordinates'] % 128 == 0:
                                report['geometry_census'] = dict(census); atomic_json(output, report)
                            if stop:
                                break
                        if stop: break
                    if stop: break
                if stop: break
            if stop: break
        if stop: break
    report['complete_neighborhood'] = not stop
    for row in sorted(report['survivors'], key=lambda r: r['geometry']['nullity']):
        if report['witness'] is not None or time.monotonic() >= deadline-.1 or report['fit_attempts'] >= 16:
            break
        row['fit'] = fit(ctx, row['G'], row['D'], row['geometry'], seeds=seeds,
                         seconds=min(2, deadline-time.monotonic()), minimum_retired=minimum_retired)
        report['fit_attempts'] += 1
        if row['fit']['witness'] is not None:
            report['witness'] = {k: row[k] for k in ('total_form', 'new_count_form', 'provenance')}
            report['witness'].update(row['fit']['witness'])
        atomic_json(output, report)
    if report['witness'] is not None:
        found = report['witness']
        # Independent integer replay of the winning new coordinate,not just packed algebra.
        values = state['A'] @ np.asarray(found['new_count_form'], dtype=np.int64)
        if np.any((values < 0) | (values > 3)) or 2*found['new_count_form'][0]+sum(found['new_count_form'][1:]) != 3:
            raise ValueError('winning new count coordinate failed literal full-source integer replay')
        remaining = [f for j, f in enumerate(state['payload']['forms']) if j not in found['selected']]
        report['raw_weighted_blocks'] = (binary_blocks if binary else blocks)(n, found['total_form'], found['wire_form'], remaining)
        report['raw_phase'] = [a ^ b for a, b in zip(state['payload']['phase'], found['affine_delta'])]
        report['predicted_physical_variables'] = state['leaf']['variables']-len(found['selected'])+output_cost
        report['status'] = 'enriched_count_signature_FOUND_requires_portable_leaf_certificate'
        report['MUST_NOT_promote_under_stale_parent_proof'] = True
        if binary:
            from compiler.sequential_count_block_lift import construct, verify
            from compiler.certified_cell_gauge import zero_word_gauge_choice, transform_program, transport_proof
            from sat_qubo.shared_inverse_leaf import metrics
            raw = construct(state['parent'], report['raw_weighted_blocks'], report['raw_phase'])
            proof = verify(state['parent'], raw)
            gauge, _score = zero_word_gauge_choice(raw, proof['all_zero_words'])
            point = transform_program(raw, gauge)
            report['proposal'] = dict(point=point, gauge=gauge, metrics=metrics(point),
                complete_verification=transport_proof(proof, raw, point, gauge),
                portable_sequential_count_DAG_certificate_NOT_yet_registered=True)
    else:
        report['complete_declared_family_exclusion'] = report['complete_neighborhood'] and all(
            r.get('fit', {}).get('status') == 'exact_no_Boolean_height_in_THIS_small_gated_space' for r in report['survivors'])
        report['status'] = ('exact_THIS_count_enrichment_neighborhood_has_no_gain' if report['complete_declared_family_exclusion']
                            else 'bounded_count_enrichment_unresolved_NOT_infeasibility')
    if binary:
        report['recovered_new_count_forms'] = [list(f) for f in sorted(seen_counts-known)]
    report.update(seconds=time.monotonic()-started, scout_seconds=time.monotonic()-search_started,
                  geometry_census=dict(census))
    atomic_json(output, report)
    print('ENRICHED_COUNTS', modulus, report['status'], 'new_counts', report['new_count_coordinates'],
          'cases', report['counter_cases'], 'survivors', len(report['survivors']), 'fits', report['fit_attempts'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--modulus', type=int, required=True)
    p.add_argument('--output', type=Path, required=True); p.add_argument('--binary-only', action='store_true')
    a = p.parse_args(); run(a.modulus, a.output.resolve(), binary=a.binary_only)

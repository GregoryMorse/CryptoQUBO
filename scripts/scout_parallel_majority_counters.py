"""Costed four-output relation cell with exact parity-pair geometry first."""
from pathlib import Path
from collections import Counter
from itertools import combinations_with_replacement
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
from compiler.parallel_majority_counter import parity_mask, prepare_pairs, screen, fit_pairs, blocks
from compiler.weighted_count_wire_completion import completion_context
from compiler.integer_count_range import prepare
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint


def run(modulus, output):
    if output.exists():
        raise ValueError('fresh source-bound parallel-majority receipt required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 12
            or any(int(s.get(k, 0)) for s in suites for k in ('errors', 'failures', 'skipped'))):
        raise ValueError('all12 native/virtual-parity/kernel controls required')
    started = time.monotonic(); state = load(modulus); fields = state['fields']; n = state['n']; full = state['full']
    source = ROOT/f'research_results/compact_campaign_20261001/round2152/bank{modulus}.json'
    saved = json.loads(source.read_bytes())
    if (saved['parent_fingerprint'] != inverse_leaf_fingerprint(state['parent'])
            or saved['source_fingerprint'] != inverse_leaf_fingerprint(state['leaf'])
            or saved['source_catalog_sha256'] != EXPECTED):
        raise ValueError('verified readout enrichment uses another actual source')
    add_wires(state, saved['result']['new_forms'], '2152_exact_new_readout')
    ctx = completion_context(prepare(state['B']), np.column_stack([v//2 for v in state['old_values']]))
    anchor = state['physical'][0]; bank = prepare_pairs(ctx, state['wires'], anchor)
    report = dict(status='parallel_majority_counter_scout_running', modulus=modulus,
        source_catalog_sha256=EXPECTED, source_fingerprint=inverse_leaf_fingerprint(state['leaf']),
        parent_fingerprint=inverse_leaf_fingerprint(state['parent']), source_files_sha256=state['source_hashes'],
        readout_enrichment_sha256=sha(source), source_counts=len(fields), known_readouts=len(bank['wires']),
        known_pair_virtual_minor_classes=len(bank['seeds']), complete_parent_rows=len(state['B']),
        raw_count_pairs=0, unique_total_forms=0, unique_D_masks=0, geometry_cases=0,
        geometry_census={}, survivors=[], proof_examples={}, pair_fits=0, witness=None,
        new_physical_outputs=4, minimum_retired_old=5, catalog_mutated=False,
        uniform_linear_compiler_proved=False,
        scope='All recovered count pairs with repetition and complements. EXACT D-mask deduplication: these four-output cells depend ONLY on D=1[2<=S<=4]. ANY physical-GF2-affine even-center readout-pair parity screened first; finite verified Boolean pairs fitted only after that. Virtual parity is NOT required to be integer-affine Boolean. Not arbitrary DAGs or counts.')
    atomic_json(output, report); search_started = time.monotonic(); deadline = search_started+120
    totals = set(); candidates = {}; form_score = lambda f: (max(map(abs, f)), sum(map(abs, f)), f)
    for i, j in combinations_with_replacement(range(len(fields)), 2):
        for flip in (0, 1):
            report['raw_count_pairs'] += 1; first, second = fields[i], fields[j]
            other = second['complement'] if flip else second['form']
            raw = tuple(a+b for a, b in zip(first['form'], other))
            key = min(raw, (6-raw[0], *[-v for v in raw[1:]]))
            if key in totals:
                continue
            totals.add(key)
            D = parity_mask(first['low'], first['high'], second['low'] ^ (full if flip else 0),
                            second['high'] ^ (full if flip else 0), full)
            if D not in candidates or form_score(key) < form_score(candidates[D]):
                candidates[D] = key
    report.update(unique_total_forms=len(totals), unique_D_masks=len(candidates)); census = Counter()
    for D, form in candidates.items():
        if time.monotonic() >= deadline-40:
            break
        result = screen(ctx, D, anchor); census[result['status']] += 1; report['geometry_cases'] += 1
        if result['status'] == 'exact_GF2_affine_space':
            report['survivors'].append(dict(total_form=list(form), D=D, geometry=result))
        elif result['status'] not in report['proof_examples']:
            report['proof_examples'][result['status']] = dict(total_form=list(form), D=D, geometry=result)
        if report['geometry_cases'] % 256 == 0:
            report['geometry_census'] = dict(census); atomic_json(output, report)
    report['geometry_census_complete'] = report['geometry_cases'] == len(candidates)
    ordered = sorted(report['survivors'], key=lambda r: (
        -max(s.bit_count() for s in r['geometry']['productive_old_subsets']), r['geometry']['nullity']))
    for row in ordered:
        left = deadline-time.monotonic()
        if left < .1 or report['pair_fits'] >= 16:
            break
        row['pair_fit'] = fit_pairs(ctx, row['D'], bank, row['geometry'], seconds=min(3, left))
        report['pair_fits'] += 1; found = row['pair_fit']['witness']
        if found is not None and (report['witness'] is None
                or len(found['selected']) > len(report['witness']['selected'])):
            report['witness'] = dict(total_form=row['total_form'], **found)
        report['geometry_census'] = dict(census); atomic_json(output, report)
        if report['witness'] is not None and len(report['witness']['selected']) == len(state['old']):
            break
    if report['witness'] is not None:
        found = report['witness']; remaining = [f for j, f in enumerate(state['payload']['forms']) if j not in found['selected']]
        report['raw_weighted_blocks'] = blocks(n, found['total_form'], found['wire_forms'], remaining)
        report['raw_phase'] = [a ^ b for a, b in zip(state['payload']['phase'], found['affine_delta'])]
        report['predicted_physical_variables'] = state['leaf']['variables']-len(found['selected'])+4
        report['status'] = 'parallel_majority_full_care_signature_FOUND_requires_ALL_ALIAS_leaf_certificate'
        report['MUST_NOT_promote_under_unique_binary_proof'] = True
    else:
        report['no_possible_parity_completion_in_THIS_counter_bank'] = report['geometry_census_complete'] and not report['survivors']
        report['all_finite_pair_fits_completed'] = (report['geometry_census_complete'] and all(
            r.get('pair_fit', {}).get('complete_finite_seed_bank', False) for r in report['survivors']))
        report['status'] = ('exact_THIS_parallel_majority_counter_bank_has_no_variable_gain'
            if report['no_possible_parity_completion_in_THIS_counter_bank']
            else 'parallel_majority_known_pair_scout_unresolved_NOT_general_infeasibility')
    report.update(geometry_census=dict(census), seconds=time.monotonic()-started,
                  scout_seconds=time.monotonic()-search_started)
    atomic_json(output, report)
    print('PARALLEL_MAJ', modulus, report['status'], 'D_masks', report['unique_D_masks'],
          'survivors', len(report['survivors']), 'fits', report['pair_fits'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--modulus', type=int, required=True)
    p.add_argument('--output', type=Path, required=True); a = p.parse_args(); run(a.modulus, a.output.resolve())

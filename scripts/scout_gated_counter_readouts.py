"""Counter->gate with an independently SYNTHESIZED Boolean second readout."""
from pathlib import Path
from itertools import combinations_with_replacement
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
from compiler.cascaded_counter_cells import counter_bits, gated_profiles
from compiler.weighted_count_wire_completion import completion_context
from compiler.integer_count_range import prepare
from compiler.gated_affine_readout import geometry, fit
from compiler.binary_count_packets import coordinates_if_in_span
from compiler.sequential_count_block_lift import construct, verify, counter_gate_blocks
from compiler.certified_cell_gauge import zero_word_gauge_choice, transform_program, transport_proof
from compiler.affine_port_lift_certificate import MATERIAL, KINDS
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint, metrics


def run(output, modulus):
    if output.exists():
        raise ValueError('fresh source-bound gated-counter scout required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 18
            or any(int(s.get(k, 0)) for s in suites for k in ('errors', 'failures', 'skipped'))):
        raise ValueError('all18 packed/height/sequential controls must pass')
    started = time.monotonic(); state = load(modulus); n = state['n']; fields = state['fields']
    source = ROOT/f'research_results/compact_campaign_20261001/round2152/bank{modulus}.json'
    saved = json.loads(source.read_bytes())
    if (saved['parent_fingerprint'] != inverse_leaf_fingerprint(state['parent'])
            or saved['source_fingerprint'] != inverse_leaf_fingerprint(state['leaf'])
            or saved['source_catalog_sha256'] != EXPECTED):
        raise ValueError('Boolean bank enrichment uses another actual source')
    add_wires(state, saved['result']['new_forms'], '2152_exact_new_readout')
    wires = state['wires']; physical = [i for i, w in enumerate(wires)
        if w['form'][0] == 0 and sum(v != 0 for v in w['form'][1:]) == 1 and 1 in w['form'][1:]]
    other = [i for i in range(len(wires)) if i not in physical]
    ctx = completion_context(prepare(state['B']), np.column_stack([v//2 for v in state['old_values']]))
    minor_mask = (1 << ctx['d'])-1
    seeds = sorted({sum((wire['truth'] >> r & 1) << j for j, r in enumerate(ctx['minor'])) ^ flip
                    for wire in wires for flip in (0, minor_mask)})
    report = dict(status='gated_counter_readout_scout_running', modulus=modulus,
        source_catalog_sha256=EXPECTED, source_fingerprint=inverse_leaf_fingerprint(state['leaf']),
        parent_fingerprint=inverse_leaf_fingerprint(state['parent']), source_files_sha256=state['source_hashes'],
        Boolean_enrichment_sha256=sha(source), complete_parent_rows=len(state['B']), known_seed_readouts=len(wires),
        stages=[], prefix_forms_checked=0, geometry_profiles=0, status_census={}, proof_examples={},
        survivors=[], fit_attempts=0, best=None, proposal=None,
        single_counter_parity_diagnostic=dict(u_max_retired=0, v_max_retired=0, gray_max_retired=0,
            witness=None, scope='u/v-only parities would leave ONE genuine helper at cost2. Diagnostic only; NOT an aux0 catalog entry and no meaningless decoder exposure is used.'),
        catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='CURRENT/class count pairs and source-verified first readouts; the SECOND gate readout is ANY centered integer-affineBoolean expression,not just the finite seed bank. Three new outputs ALLcounted;4+ old retirement. Necessary GF2 geometry first,then full integer heights. Not arbitrary DAGs.')
    atomic_json(output, report); search_started = time.monotonic(); deadline = search_started+120
    census_deadline = search_started+80; census = Counter(); seen = set(); stop = False
    for name, indices, first_wires in (
            ('current_physical_first', state['current'], physical),
            ('current_other_first', state['current'], other),
            ('class_physical_first', state['representatives'], physical)):
        stage = dict(name=name, raw_prefixes=0, unique_prefixes=0, profiles=0, duplicates=0, complete=False,
                     declared_raw_prefixes=2*len(indices)*(len(indices)+1)*len(first_wires))
        report['stages'].append(stage)
        for i, j in combinations_with_replacement(indices, 2):
            for count_flip in (0, 1):
                for first_index in first_wires:
                    first = wires[first_index]
                    for first_flip in (0, 1):
                        if time.monotonic() >= census_deadline:
                            stop = True; break
                        stage['raw_prefixes'] += 1
                        parts = [fields[i]['form'], fields[j]['complement'] if count_flip else fields[j]['form'],
                                 first['complement'] if first_flip else first['form']]
                        raw = tuple(sum(p[t] for p in parts) for t in range(n+1))
                        key = min(raw, (7-raw[0], *[-v for v in raw[1:]]))
                        if key in seen:
                            stage['duplicates'] += 1; continue
                        seen.add(key); stage['unique_prefixes'] += 1; report['prefix_forms_checked'] += 1
                        u, v = counter_bits(fields[i]['low'], fields[i]['high'],
                            fields[j]['low'] ^ (state['full'] if count_flip else 0),
                            fields[j]['high'] ^ (state['full'] if count_flip else 0),
                            first['truth'] ^ (state['full'] if first_flip else 0))
                        if key != raw:
                            u ^= state['full']; v ^= state['full']
                        diagnostic = report['single_counter_parity_diagnostic']
                        for label, truth in (('u', u), ('v', v), ('gray', u ^ v)):
                            word = coordinates_if_in_span(state['span'].basis, truth)
                            if word is not None:
                                retired = (word >> (n+1)).bit_count()
                                diagnostic[label+'_max_retired'] = max(diagnostic[label+'_max_retired'], retired)
                                if label != 'gray' and retired >= 3 and diagnostic['witness'] is None:
                                    diagnostic['witness'] = dict(label=label, counter_form=list(key),
                                        selected=[a for a in range(len(state['old'])) if word >> (n+1+a) & 1],
                                        affine_delta=[word >> a & 1 for a in range(n+1)],
                                        physical_counter_outputs=2, genuine_auxiliary_outputs=1,
                                        NOT_promoted_or_disguised_as_aux0=True)
                        for kind, phase, G, D in gated_profiles(u, v, state['full']):
                            result = geometry(ctx, G, D, minimum_retired=4)
                            report['geometry_profiles'] += 1; stage['profiles'] += 1; census[result['status']] += 1
                            if result['status'] == 'exact_GF2_affine_space':
                                report['survivors'].append(dict(counter_form=list(key), gate_kind=kind, gate_phase=phase,
                                    G=G, D=D, geometry=result))
                            elif kind+':'+result['status'] not in report['proof_examples']:
                                report['proof_examples'][kind+':'+result['status']] = dict(counter_form=list(key),
                                    gate_kind=kind, gate_phase=phase, geometry=result)
                        if report['prefix_forms_checked'] % 256 == 0:
                            report['status_census'] = dict(census); atomic_json(output, report)
                    if stop:
                        break
                if stop:
                    break
            if stop:
                break
        stage['complete'] = not stop and stage['raw_prefixes'] == stage['declared_raw_prefixes']
        report['status_census'] = dict(census); atomic_json(output, report)
        if stop:
            break
    report['survivors'].sort(key=lambda r: (-max(s.bit_count() for s in r['geometry']['productive_old_subsets']),
        r['geometry']['nullity'], max(map(abs, r['counter_form'])), sum(map(abs, r['counter_form']))))
    for record in report['survivors']:
        left = deadline-time.monotonic()
        if left < .1 or report['fit_attempts'] >= 16:
            break
        result = fit(ctx, record['G'], record['D'], record['geometry'], seeds=seeds,
                     seconds=min(2, left), minimum_retired=4)
        record['fit'] = result; report['fit_attempts'] += 1
        if result['witness'] is not None:
            found = result['witness']; report['best'] = dict(counter_form=record['counter_form'],
                gate_kind=record['gate_kind'], gate_phase=record['gate_phase'], **found)
            remaining = [f for j, f in enumerate(state['payload']['forms']) if j not in found['selected']]
            blocks = counter_gate_blocks(n, record['counter_form'], record['gate_kind'], record['gate_phase'],
                                         found['wire_form'], remaining)
            phase = [a ^ b for a, b in zip(state['payload']['phase'], found['affine_delta'])]
            raw = construct(state['parent'], blocks, phase); proof = verify(state['parent'], raw)
            if raw['variables'] != state['leaf']['variables']-len(found['selected'])+3:
                raise ValueError('gated counter physical-variable accounting changed')
            gauge, _score = zero_word_gauge_choice(raw, proof['all_zero_words'])
            point = transform_program(raw, gauge); transported = transport_proof(proof, raw, point, gauge)
            point['metrics'] = metrics(point)
            report['proposal'] = dict(point=point, raw_blocks=blocks, raw_phase=phase, gauge=gauge,
                complete_verification=transported,
                parent={k: state['parent'][k] for k in (*MATERIAL, *KINDS, 'certified_cell_program') if k in state['parent']},
                portable_sequential_count_DAG_certificate_NOT_yet_registered=True,
                MUST_NOT_publish_under_stale_independent_cell_proof=True)
            report['status'] = 'verified_synthesized_readout_cascade_NEEDS_PORTABLE_certificate'
        report['status_census'] = dict(census); atomic_json(output, report)
        if report['proposal'] is not None:
            break
    report['geometry_census_complete'] = len(report['stages']) == 3 and all(s['complete'] for s in report['stages'])
    report['complete_exclusion'] = (report['geometry_census_complete'] and all(
        r.get('fit', {}).get('status') == 'exact_no_Boolean_height_in_THIS_small_gated_space' for r in report['survivors']))
    if report['proposal'] is None:
        report['status'] = ('exact_THIS_gated_cascade_family_has_no_variable_gain' if report['complete_exclusion']
                           else 'bounded_gated_counter_readout_scout_unresolved_NOT_infeasibility')
    report.update(status_census=dict(census), seconds=time.monotonic()-started,
                  scout_seconds=time.monotonic()-search_started)
    atomic_json(output, report)
    print('GATED_COUNTER_READOUT', modulus, report['status'], 'prefixes', report['prefix_forms_checked'],
          'profiles', report['geometry_profiles'], 'survivors', len(report['survivors']),
          'fits', report['fit_attempts'], 'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--modulus', type=int, required=True)
    p.add_argument('--output', type=Path, required=True); a = p.parse_args(); run(a.output.resolve(), a.modulus)

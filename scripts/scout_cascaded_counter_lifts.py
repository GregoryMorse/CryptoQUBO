"""Three-port counter->AND/majority DAG,strict4+old-state retirement."""
from pathlib import Path
from itertools import combinations_with_replacement
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.current_cell_source import load, add_wires, EXPECTED
from compiler.cascaded_counter_cells import counter_bits, representatives
from compiler.binary_count_packets import coordinates_if_in_span
from compiler.sequential_count_block_lift import construct, verify
from compiler.certified_cell_gauge import zero_word_gauge_choice, transform_program, transport_proof
from compiler.affine_port_lift_certificate import MATERIAL, KINDS
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint, metrics


def run(output, modulus):
    if output.exists():
        raise ValueError('fresh cascaded-counter result required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 14
            or any(int(s.get(k, 0)) for s in suites for k in ('errors', 'failures', 'skipped'))):
        raise ValueError('all14 exact sequential/counter controls must pass')
    started = time.monotonic(); state = load(modulus); n = state['n']; fields = state['fields']
    audit_source = ROOT/f'research_results/compact_campaign_20261001/round2152/bank{modulus}.json'
    enrichment = dict(source=str(audit_source.relative_to(ROOT)), new_forms_used=0)
    if audit_source.exists():
        saved = json.loads(audit_source.read_bytes())
        if (saved['parent_fingerprint'] != inverse_leaf_fingerprint(state['parent'])
                or saved['source_fingerprint'] != inverse_leaf_fingerprint(state['leaf'])
                or saved['source_catalog_sha256'] != EXPECTED):
            raise ValueError('Boolean bank audit uses a different actual source')
        before = len(state['wires']); add_wires(state, saved['result']['new_forms'], '2152_exact_new_readout')
        enrichment.update(source_sha256=sha(audit_source), new_forms_used=len(state['wires'])-before,
                          bank_complete=saved['result']['bank_complete'])
    wires = state['wires']; physical_wires = [i for i, w in enumerate(wires)
        if w['form'][0] == 0 and sum(v != 0 for v in w['form'][1:]) == 1 and 1 in w['form'][1:]]
    report = dict(status='cascaded_counter_scout_running', modulus=modulus,
        source_catalog_sha256=EXPECTED, source_fingerprint=inverse_leaf_fingerprint(state['leaf']),
        parent_fingerprint=inverse_leaf_fingerprint(state['parent']), source_files_sha256=state['source_hashes'],
        readout_enrichment=enrichment, complete_parent_rows=len(state['B']), known_readouts=len(wires),
        stages=[], checks=0, span_matches=0, best=None, proposal=None,
        catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='Three NEWports:u/v from a binary2/4counter on verified countA+B+wire,then z from AND/MAJ on u/v and a known parent readout. All3 decoded parity contributions retained. Finite declared count/wire banks,not arbitrary DAGs or global minima.')
    atomic_json(output, report); search_started = time.monotonic(); deadline = search_started+90
    best_score = None; stop = False
    for name, indices, first_wires, second_mode in (
            ('current_counts_same_wire', state['current'], list(range(len(wires))), 'same'),
            ('class_counts_same_wire', state['representatives'], list(range(len(wires))), 'same'),
            ('current_counts_physical_first_all_second', state['current'], physical_wires, 'all')):
        per_counter = 12 if second_mode == 'same' else 8*len(wires)
        stage = dict(name=name, checks=0, complete=False,
            declared_checks=2*len(indices)*(len(indices)+1)*len(first_wires)*per_counter)
        report['stages'].append(stage)
        for i, j in combinations_with_replacement(indices, 2):
            for count_flip in (0, 1):
                b0 = fields[j]['low'] ^ (state['full'] if count_flip else 0)
                b1 = fields[j]['high'] ^ (state['full'] if count_flip else 0)
                for first_index in first_wires:
                    first = wires[first_index]
                    for first_flip in (0, 1):
                        if time.monotonic() >= deadline:
                            stop = True; break
                        u, v = counter_bits(fields[i]['low'], fields[i]['high'], b0, b1,
                            first['truth'] ^ (state['full'] if first_flip else 0))
                        gray = u ^ v
                        second_indices = (first_index,) if second_mode == 'same' else range(len(wires))
                        for second_index in second_indices:
                            for kind, phase, z in representatives(u, v, wires[second_index]['truth'],
                                    state['full'], include_uv=second_mode == 'same'):
                                stage['checks'] += 1; report['checks'] += 1
                                word = coordinates_if_in_span(state['span'].basis, gray ^ z)
                                if word is None:
                                    continue
                                report['span_matches'] += 1
                                selected = [a for a in range(len(state['old'])) if word >> (n+1+a) & 1]
                                if len(selected) < 4:
                                    continue
                                parts = [fields[i]['form'], fields[j]['complement'] if count_flip else fields[j]['form'],
                                         first['complement'] if first_flip else first['form']]
                                form = [sum(p[t] for p in parts) for t in range(n+1)]
                                score = (-len(selected), max(map(abs, form)), sum(map(abs, form)),
                                         sum(map(abs, wires[second_index]['form'])), kind, phase)
                                if best_score is None or score < best_score:
                                    best_score = score
                                    report['best'] = dict(counter_form=form, count_indices=[i, j],
                                        second_count_complement=count_flip, first_wire=first_index,
                                        first_wire_complement=first_flip, second_wire=second_index,
                                        second_wire_form=list(wires[second_index]['form']), gate_kind=kind, gate_phase=phase,
                                        selected=selected, affine_delta=[word >> a & 1 for a in range(n+1)])
                            if time.monotonic() >= deadline:
                                stop = True; break
                        if stop:
                            break
                    if stop:
                        break
                if stop:
                    break
            if stop:
                break
        stage['complete'] = not stop and stage['checks'] == stage['declared_checks']
        atomic_json(output, report)
        if stop:
            break
    report['complete_declared_family'] = (len(report['stages']) == 3 and all(s['complete'] for s in report['stages']))
    if report['best'] is not None:
        best = report['best']; first = dict(form=best['counter_form'], weights=[2, 4])
        u = [0]*(n+3); u[n+1] = 1
        v = [0]*(n+3); v[n+2] = 1
        wire = [*best['second_wire_form'], 0, 0]
        parts = {'and_uv': [u, v], 'and_uw': [u, wire], 'and_vw': [v, wire], 'majority': [u, v, wire]}[best['gate_kind']]
        oriented = [([1-p[0], *[-a for a in p[1:]]] if best['gate_phase'] >> j & 1 else p)
                    for j, p in enumerate(parts)]
        second = dict(form=[sum(p[j] for p in oriented) for j in range(n+3)], weights=[2])
        blocks = [first, second]; available = n+3
        for j, form in enumerate(state['payload']['forms']):
            if j not in best['selected']:
                blocks.append(dict(form=[*form, *([0]*(available-n))], weights=[2])); available += 1
        phase = [a ^ b for a, b in zip(state['payload']['phase'], best['affine_delta'])]
        raw = construct(state['parent'], blocks, phase); proof = verify(state['parent'], raw)
        if raw['variables'] != state['leaf']['variables']-len(best['selected'])+3:
            raise ValueError('cascaded physical variable accounting changed')
        gauge, _rank = zero_word_gauge_choice(raw, proof['all_zero_words'])
        point = transform_program(raw, gauge); transported = transport_proof(proof, raw, point, gauge)
        point['metrics'] = metrics(point)
        report['proposal'] = dict(point=point, raw_blocks=blocks, raw_phase=phase, gauge=gauge,
            complete_verification=transported,
            parent={k: state['parent'][k] for k in (*MATERIAL, *KINDS, 'certified_cell_program') if k in state['parent']},
            portable_sequential_count_DAG_certificate_NOT_yet_registered=True,
            MUST_NOT_publish_under_stale_independent_cell_proof=True)
        report['status'] = 'verified_cascaded_counter_prototype_NEEDS_PORTABLE_certificate'
    else:
        report['status'] = ('exact_THIS_cascaded_counter_bank_has_no_variable_gain' if report['complete_declared_family']
                           else 'bounded_cascaded_counter_scout_unresolved_NOT_infeasibility')
    report.update(seconds=time.monotonic()-started, scout_seconds=time.monotonic()-search_started)
    atomic_json(output, report)
    print('CASCADED_COUNTER_SCOUT', modulus, report['status'], 'checks', report['checks'],
          'best', None if report['best'] is None else len(report['best']['selected']),
          'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--modulus', type=int, required=True)
    p.add_argument('--output', type=Path, required=True); a = p.parse_args(); run(a.output.resolve(), a.modulus)

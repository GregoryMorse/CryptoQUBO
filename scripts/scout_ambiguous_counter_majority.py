"""Search alias-preserving nonbinary-counter->MAJ replacements on complete care."""
from pathlib import Path
from itertools import combinations_with_replacement
from collections import Counter
import argparse
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.current_cell_source import load, EXPECTED
from compiler.ambiguous_counter_majority import signature, blocks
from compiler.weighted_count_wire_completion import completion_context
from compiler.integer_count_range import prepare
from compiler.gated_affine_readout import geometry, fit
from compiler.binary_count_packets import coordinates_if_in_span
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint


def run(modulus, output, *, counter_parity=True):
    if output.exists():
        raise ValueError('fresh ambiguous-counter receipt required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 7
            or any(int(s.get(k, 0)) for s in suites for k in ('errors', 'failures', 'skipped'))):
        raise ValueError('all alias/native/gated controls must pass before frontier')
    started = time.monotonic(); state = load(modulus); n = state['n']; fields = state['fields']
    ctx = completion_context(prepare(state['B']), np.column_stack([v//2 for v in state['old_values']]))
    minor_mask = (1 << ctx['d'])-1
    seeds = sorted({sum((wire['truth'] >> r & 1) << j for j, r in enumerate(ctx['minor'])) ^ flip
                    for wire in state['wires'] for flip in (0, minor_mask)})
    report = dict(status='ambiguous_counter_majority_running', modulus=modulus,
        source_catalog_sha256=EXPECTED, source_fingerprint=inverse_leaf_fingerprint(state['leaf']),
        parent_fingerprint=inverse_leaf_fingerprint(state['parent']), source_files_sha256=state['source_hashes'],
        complete_parent_rows=len(state['B']), source_counts=len(fields),
        stages=[], cases=0, status_census={}, survivors=[], fit_attempts=0, witness=None,
        new_physical_outputs=3, minimum_retired_old=4,
        include_counter_parity=counter_parity, added_genuine_helper_outputs=0 if counter_parity else 2,
        new_output_decoder_mask=[int(counter_parity), int(counter_parity), 1],
        catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='S=A+B for ALL source-recovered count forms with repetition and complements, modulo exact reflection. RootP(S-2u-3v),thenMAJ(u,v,w),ANY centered integer-affineBoolean w. Both S3 aliases retained. Tests constant wires0/1 too. Decoder mask explicitly records genuine helpers; ALL3physical outputs charged. Not arbitrary weighted roots or DAGs.')
    atomic_json(output, report); search_started = time.monotonic(); deadline = search_started+120
    census_deadline = search_started+80; census = Counter(); seen = set(); stop = False
    for name, indices in (('current', state['current']), ('classes', state['representatives']),
                          ('all_recovered', list(range(len(fields))))):
        stage = dict(name=name, raw_cases=0, unique_cases=0, complete=False,
                     declared_raw_cases=len(indices)*(len(indices)+1))
        report['stages'].append(stage)
        for i, j in combinations_with_replacement(indices, 2):
            for flip in (0, 1):
                if time.monotonic() >= census_deadline:
                    stop = True; break
                stage['raw_cases'] += 1
                f, g = fields[i], fields[j]
                other = g['complement'] if flip else g['form']
                raw = tuple(a+b for a, b in zip(f['form'], other))
                reflected = (6-raw[0], *[-v for v in raw[1:]])
                key = min(raw, reflected)
                if key in seen:
                    continue
                seen.add(key); report['cases'] += 1; stage['unique_cases'] += 1
                G, D = signature(f['low'], f['high'], g['low'] ^ (state['full'] if flip else 0),
                                 g['high'] ^ (state['full'] if flip else 0), state['full'],
                                 include_counter_parity=counter_parity)
                if key != raw:
                    # S->6-S complements u,v; taking w->1-w complements z.
                    # Either z alone or u^v^z complements; phase absorbs1.
                    G ^= D ^ state['full']
                for constant in (0, 1):
                    word = coordinates_if_in_span(state['span'].basis, G ^ (D if constant else 0))
                    if word is not None and (word >> (n+1)).bit_count() >= 4:
                        found = dict(wire_form=[constant]+[0]*n,
                            selected=[a for a in range(len(state['old'])) if word >> (n+1+a) & 1],
                            affine_delta=[word >> a & 1 for a in range(n+1)])
                        report['witness'] = dict(total_form=list(key), **found)
                        break
                if report['witness']:
                    stop = True; break
                result = geometry(ctx, G, D)
                census[result['status']] += 1
                if result['status'] == 'exact_GF2_affine_space':
                    report['survivors'].append(dict(total_form=list(key), G=G, D=D, geometry=result))
                if report['cases'] % 256 == 0:
                    report['status_census'] = dict(census); atomic_json(output, report)
            if stop:
                break
        stage['complete'] = not stop and stage['raw_cases'] == stage['declared_raw_cases']
        report['status_census'] = dict(census); atomic_json(output, report)
        if stop:
            break
    for row in sorted(report['survivors'], key=lambda r: r['geometry']['nullity']):
        if report['witness'] is not None or time.monotonic() >= deadline-.1 or report['fit_attempts'] >= 20:
            break
        row['fit'] = fit(ctx, row['G'], row['D'], row['geometry'], seeds=seeds,
                         seconds=min(2, deadline-time.monotonic()))
        report['fit_attempts'] += 1
        if row['fit']['witness'] is not None:
            report['witness'] = dict(total_form=row['total_form'], **row['fit']['witness'])
        atomic_json(output, report)
    if report['witness'] is not None:
        found = report['witness']; remaining = [f for j, f in enumerate(state['payload']['forms']) if j not in found['selected']]
        report['raw_weighted_blocks'] = blocks(n, found['total_form'], found['wire_form'], remaining)
        report['raw_phase'] = [a ^ b for a, b in zip(state['payload']['phase'], found['affine_delta'])]
        report['predicted_physical_variables'] = state['leaf']['variables']-len(found['selected'])+3
        report['status'] = 'full_care_alias_preserving_signature_FOUND_requires_ALL_ALIAS_leaf_certificate'
        report['MUST_NOT_promote_under_unique_binary_proof'] = True
    else:
        complete = len(report['stages']) == 3 and all(s['complete'] for s in report['stages'])
        report['geometry_census_complete'] = complete
        report['complete_declared_family_exclusion'] = complete and all(
            r.get('fit', {}).get('status') == 'exact_no_Boolean_height_in_THIS_small_gated_space' for r in report['survivors'])
        report['status'] = ('exact_THIS_ambiguous_counter_majority_family_has_no_variable_gain'
            if report['complete_declared_family_exclusion'] else 'bounded_ambiguous_counter_majority_unresolved_NOT_infeasibility')
    report.update(seconds=time.monotonic()-started, scout_seconds=time.monotonic()-search_started, status_census=dict(census))
    atomic_json(output, report)
    print('AMBIGUOUS_COUNTER_MAJ', modulus, report['status'], 'cases', report['cases'],
          'survivors', len(report['survivors']), 'fits', report['fit_attempts'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--modulus', type=int, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--counter-parity', type=int, choices=(0, 1), default=1)
    a = p.parse_args(); run(a.modulus, a.output.resolve(), counter_parity=bool(a.counter_parity))

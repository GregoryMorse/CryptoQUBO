"""Recovered two-count windows with ANY centered affine Boolean readout.

Try binary/non-adjacent two-output roots. Necessary geometry is exact GF2,
then Boolean integer heights, then complete parent/child energy/arithmetic.
This is a bounded finite grammar scout, not a global infeasibility theorem.
"""
from pathlib import Path
from itertools import combinations_with_replacement
from collections import Counter
import argparse
import copy
import json
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.weighted_count_wire_completion import completion_context, root_geometry, root_witness
from compiler.integer_count_range import prepare
from compiler.zero_chart_dyadic_lift import chart
from compiler.three_count_wire_completion import linear_space
from scripts.scan_non_dyadic_count_packets import propose
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    verify_shared_leaf_certificate, inverse_leaf_fingerprint)


def run(output, modulus, seconds):
    if (output.exists() or modulus not in (16384, 32768) or not 5 <= seconds <= 180
            or sha(SHARED_CATALOG) != 'd9d876093f39b856e520ebd5c5416789ce2351b942a23b83a45e12defbfcd796'):
        raise ValueError('fresh source-bound bounded two-count query required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 19
            or any(int(s.get(k, 0)) for s in suites for k in ('errors', 'failures', 'skipped'))):
        raise ValueError('all19 exact scalar/GF2 controls must pass')
    started = time.monotonic(); leaf = compile_shared_inverse_leaf(modulus)
    payload = leaf['affine_port_lift']; parent = copy.deepcopy(payload['parent'])
    parent['verification'] = verify_shared_leaf_certificate(parent)
    zeros, columns, _ = chart(parent); n = parent['variables']
    words = np.asarray(zeros, dtype=np.uint64)
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B)); full = (1 << len(B))-1
    old_values = [A @ np.asarray(f, dtype=np.int64) for f in payload['forms']]
    if any(np.any((v < 0) | (v > 3)) for v in old_values):
        raise ValueError('source current count ranges changed')
    old = np.column_stack([v//2 for v in old_values])
    affine = BinarySpan((full, *columns))
    span = BinarySpan((full, *columns, *(bit_column(v) for v in old.T)))
    if len(span.basis) != n+1+len(old_values):
        raise ValueError('full affine/old-state independence required')
    source = ROOT/f'research_results/compact_campaign_20261001/round2138/recovered{modulus}.json'
    saved = json.loads(source.read_bytes())
    if (saved['source_fingerprint'] != inverse_leaf_fingerprint(leaf)
            or saved['parent_fingerprint'] != inverse_leaf_fingerprint(parent)):
        raise ValueError('recovered labels belong to a different parent or leaf')
    fields = []
    for row in saved['count_bank']:
        form = row['form']
        if (len(form) != n+1 or any(type(v) is not int for v in form)
                or sum(map(abs, form)) >= 2**20 or 2*form[0]+sum(form[1:]) != 3):
            raise ValueError('bounded centered integer count form required')
        values = A @ np.asarray(form, dtype=np.int64)
        if np.any((values < 0) | (values > 3)):
            raise ValueError('recovered count failed independent complete-parent replay')
        fields.append(dict(form=tuple(form), complement=(3-form[0], *[-v for v in form[1:]]),
            values=values, code=affine.reduce(bit_column(values//2))[0], current=row['current']))
    if not 3 <= len(fields) <= 128:
        raise ValueError('bounded recovered count bank required')
    groups = {}
    for i, f in enumerate(fields):
        groups.setdefault(f['code'], []).append(i)
    key = lambda i: (max(map(abs, fields[i]['form'])), sum(map(abs, fields[i]['form'])), fields[i]['form'])
    representatives = sorted({*(min(v, key=key) for v in groups.values()),
                             *(i for i, f in enumerate(fields) if f['current'])})
    ctx = completion_context(prepare(B), old)
    weights = [(2, 4), (3, 5), (4, 6), (5, 7), (6, 8)]
    weights += [w for w in combinations_with_replacement(range(2, 9), 2)
                if sum(w) % 2 == 0 and w not in weights]
    report = dict(status='weighted_two_count_scout_running', modulus=modulus,
        source_catalog_sha256=sha(SHARED_CATALOG), source_fingerprint=inverse_leaf_fingerprint(leaf),
        parent_fingerprint=inverse_leaf_fingerprint(parent), recovered_source_sha256=sha(source),
        complete_parent_rows=len(B), canonical_count_forms=len(fields), representative_forms=len(representatives),
        output_weights=[list(w) for w in weights], stages=[], cases=0, status_census={},
        height_words_checked=0, unresolved_height_spaces=[], interesting_cases=[], proposal=None,
        catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='Two counts WITH repetition from THIS recovered bank, all complements modulo exact sum reflection; ANY centered integer-affine Boolean readout and free affine phase; retire3+ current states. Not arbitrary counts, multiple readouts, other parents or a uniform compiler.')
    atomic_json(output, report); search_started = time.monotonic(); deadline = search_started+seconds
    seen = set(); census = Counter(); stop = False
    for name, indices, weight_bank in (
            ('binary_class_representatives', representatives, [(2, 4)]),
            ('binary_all_recovered', list(range(len(fields))), [(2, 4)]),
            ('other_weights_class_representatives', representatives, weights[1:]),
            ('other_weights_all_recovered', list(range(len(fields))), weights[1:])):
        stage = dict(name=name, raw_cases=0, unique_cases=0, duplicates=0, complete=False,
            declared_raw_cases=2*len(indices)*(len(indices)+1)//2*len(weight_bank))
        report['stages'].append(stage)
        for i, j in combinations_with_replacement(indices, 2):
            for flip in (0, 1):
                raw = tuple(a+b for a, b in zip(fields[i]['form'],
                    fields[j]['complement'] if flip else fields[j]['form']))
                form = min(raw, (6-raw[0], *[-v for v in raw[1:]]))
                U = fields[i]['values']+(3-fields[j]['values'] if flip else fields[j]['values'])
                if form != raw:
                    U = 6-U
                for output_weights in weight_bank:
                    if time.monotonic() >= deadline:
                        stop = True; break
                    stage['raw_cases'] += 1
                    case = (form, output_weights)
                    if case in seen:
                        stage['duplicates'] += 1; continue
                    seen.add(case); stage['unique_cases'] += 1; report['cases'] += 1
                    shift = (sum(output_weights)-6)//2
                    result = root_geometry(ctx, U, output_weights, shift=shift, productive_only=True)
                    census[result['status']] += 1
                    record = dict(form=list(form), weights=list(output_weights), shift=shift, geometry=result)
                    if result['status'] == 'exact_GF2_affine_space' and result['productive_old_subsets']:
                        report['interesting_cases'].append(record)
                        if result['nullity'] > 14:
                            report['unresolved_height_spaces'].append(record)
                        else:
                            candidates = [result['particular']]
                            for vector in result['nullspace']:
                                candidates += [word ^ vector for word in tuple(candidates)]
                            candidates.sort(key=lambda w: (-(w >> ctx['d']).bit_count(), w))
                            checked = 0
                            for word in candidates:
                                if time.monotonic() >= deadline or report['height_words_checked'] >= 100000:
                                    report['unresolved_height_spaces'].append(record); break
                                if (word >> ctx['d']).bit_count() < 3:
                                    continue
                                checked += 1; report['height_words_checked'] += 1
                                found = root_witness(ctx, U, output_weights, word, shift=shift)
                                if found is None:
                                    continue
                                total = np.asarray(form, dtype=np.int64)+np.asarray(found['wire_form'], dtype=np.int64)
                                total[0] += shift
                                if not np.array_equal(A @ np.asarray(form, dtype=np.int64), U):
                                    raise ValueError('fast two-count sum differs from independent affine form')
                                if 2*total[0]+sum(total[1:]) != sum(output_weights)+1:
                                    raise ValueError('completed weighted root lost complement center')
                                record['winner'] = dict(word=word, **found, root_form=list(map(int, total)))
                                report['proposal'] = propose(parent, payload, found['selected'], list(map(int, total)),
                                    output_weights, found['affine_delta'], words)
                                report['status'] = 'verified_weighted_two_count_prototype_NEEDS_PORTABLE_certificate'
                                stop = True; break
                            record['height_words_checked'] = checked
                    if report['cases'] % 256 == 0:
                        report['status_census'] = dict(census); atomic_json(output, report)
                    if stop:
                        break
                if stop:
                    break
            if stop:
                break
        stage['complete'] = not stop and stage['raw_cases'] == stage['declared_raw_cases']
        report['status_census'] = dict(census); atomic_json(output, report)
        if stop:
            break
    report['complete'] = (len(report['stages']) == 4 and all(s['complete'] for s in report['stages'])
                          and not report['unresolved_height_spaces'])
    if report['proposal'] is None:
        report['status'] = ('exact_THIS_two_count_one_readout_grammar_exhausted' if report['complete']
                           else 'bounded_weighted_two_count_scout_unresolved_NOT_infeasibility')
    report.update(seconds=time.monotonic()-started, scout_seconds=time.monotonic()-search_started,
                  status_census=dict(census))
    atomic_json(output, report)
    print('WEIGHTED_TWO_COUNT_SCOUT', modulus, report['status'], 'cases', report['cases'],
          'census', dict(census), 'height', report['height_words_checked'], 'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--modulus', type=int, required=True)
    p.add_argument('--output', type=Path, required=True); p.add_argument('--seconds', type=float, default=100)
    a = p.parse_args(); run(a.output.resolve(), a.modulus, a.seconds)

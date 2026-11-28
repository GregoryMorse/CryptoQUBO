"""Two0..3counts + known Boolean readout + independently fitted readout.

Fixing ONE readout retains exact linear GF2 completion of the other.
Both are affine expressions of existing physical ports, not new variables.
Known Boolean wire seeds are tried before any bounded height enumeration.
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
from compiler.weighted_count_wire_completion import (completion_context, root_geometry,
    root_witness, two_readout_root_weights, word_with_wire_minor)
from compiler.integer_count_range import prepare
from compiler.zero_chart_dyadic_lift import chart
from compiler.majority_polarity_ports import orbit_wires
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
        raise ValueError('fresh current source-bound two-readout query required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 23
            or any(int(s.get(k, 0)) for s in suites for k in ('errors', 'failures', 'skipped'))):
        raise ValueError('all23 exact scalar/GF2 controls must pass')
    started = time.monotonic(); leaf = compile_shared_inverse_leaf(modulus)
    payload = leaf['affine_port_lift']; parent = copy.deepcopy(payload['parent'])
    parent['verification'] = verify_shared_leaf_certificate(parent)
    zeros, columns, _ = chart(parent); n = parent['variables']; words = np.asarray(zeros, dtype=np.uint64)
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B)); full = (1 << len(B))-1
    old_values = [A @ np.asarray(f, dtype=np.int64) for f in payload['forms']]
    if any(np.any((v < 0) | (v > 3)) for v in old_values):
        raise ValueError('source current count ranges changed')
    old = np.column_stack([v//2 for v in old_values])
    affine = BinarySpan((full, *columns))
    if len(BinarySpan((full, *columns, *(bit_column(v) for v in old.T))).basis) != n+1+len(old_values):
        raise ValueError('full affine/old-state independence required')
    source = ROOT/f'research_results/compact_campaign_20261001/round2138/recovered{modulus}.json'
    saved = json.loads(source.read_bytes())
    if (saved['source_fingerprint'] != inverse_leaf_fingerprint(leaf)
            or saved['parent_fingerprint'] != inverse_leaf_fingerprint(parent)):
        raise ValueError('count labels belong to a different actual parent or leaf')
    canonical = lambda f: min(tuple(f), (3-f[0], *[-v for v in f[1:]]))
    current_keys = {canonical(f) for f in payload['forms']}
    fields = []
    for row in saved['count_bank']:
        form = row['form']
        if (len(form) != n+1 or any(type(v) is not int for v in form)
                or sum(map(abs, form)) >= 2**20 or 2*form[0]+sum(form[1:]) != 3):
            raise ValueError('bounded centered integer count required')
        values = A @ np.asarray(form, dtype=np.int64)
        if np.any((values < 0) | (values > 3)):
            raise ValueError('recovered count failed complete-parent range replay')
        fields.append(dict(form=tuple(form), complement=(3-form[0], *[-v for v in form[1:]]),
            values=values, code=affine.reduce(bit_column(values//2))[0], current=tuple(form) in current_keys))
    if not 3 <= len(fields) <= 128 or len({f['form'] for f in fields}) != len(fields):
        raise ValueError('bounded nonduplicate count bank required')
    current = [i for i, f in enumerate(fields) if f['current']]
    if len(current) != len(current_keys):
        raise ValueError('recovered bank is missing a current count form')
    groups = {}
    for i, f in enumerate(fields):
        groups.setdefault(f['code'], []).append(i)
    score = lambda i: (max(map(abs, fields[i]['form'])), sum(map(abs, fields[i]['form'])), fields[i]['form'])
    representatives = sorted({*current, *(min(g, key=score) for g in groups.values())})
    ctx = completion_context(prepare(B), old); known = {}; readout_sources = {}
    def add_readout(form):
        if (len(form) != n+1 or any(type(v) is not int for v in form)
                or sum(map(abs, form)) >= 2**20 or 2*form[0]+sum(form[1:]) != 1):
            raise ValueError('bounded centered affine readout required')
        key = min(tuple(form), (1-form[0], *[-v for v in form[1:]]))
        if key in known:
            return
        values = A @ np.asarray(key, dtype=np.int64)
        if np.any((values != 0) & (values != 1)):
            raise ValueError('readout failed complete actual-parent Boolean replay')
        known[key] = dict(form=key, complement=(1-key[0], *[-v for v in key[1:]]), values=values)
    if modulus == 32768:
        wire_source = ROOT/'research_results/compact_campaign_20261001/round2086/cosets.json'
        if sha(wire_source) != '1a5ccb42e79b6cb46f07cb8cac9bf00d3f2e2aa2493a0a8a3bcd9a7e700193ac':
            raise ValueError('source-pinned141-readout bank changed')
        data = json.loads(wire_source.read_bytes())
        if data['parent_fingerprint'] != inverse_leaf_fingerprint(parent):
            raise ValueError('readout bank belongs to a different actual parent')
        readout_sources[str(wire_source.relative_to(ROOT))] = sha(wire_source)
        for row in data['wires']:
            add_readout(row['form'])
    else:
        available, added, audit = orbit_wires(parent, list(map(int, words)))
        readout_sources['source_bound_polarity_orbits'] = audit
        for port in (*available, *added):
            form = [port['form']['constant']]+[0]*n
            for i, value in port['form']['terms']:
                form[i+1] += value
            add_readout(form)
    for j in range(n):
        add_readout([0]+[int(i == j) for i in range(n)])
    wires = sorted(known.values(), key=lambda f: (sum(map(abs, f['form'])), f['form']))
    if not 1 <= len(wires) <= 320:
        raise ValueError('bounded readout dictionary required')
    seed_minors = sorted({sum(int(v) << j for j, v in enumerate(
        (1-wire['values'] if flip else wire['values'])[ctx['minor']]))
        for wire in wires for flip in (0, 1)})
    weights = sorted(two_readout_root_weights(), key=lambda w: (w[0]*w[1], w))
    report = dict(status='two_readout_scout_running', modulus=modulus,
        source_catalog_sha256=sha(SHARED_CATALOG), source_fingerprint=inverse_leaf_fingerprint(leaf),
        parent_fingerprint=inverse_leaf_fingerprint(parent), recovered_count_source_sha256=sha(source),
        readout_sources=readout_sources, complete_parent_rows=len(B), count_forms=len(fields),
        current_count_forms=len(current), representative_count_forms=len(representatives),
        known_Boolean_readouts=len(wires), fixed_wire_seed_minors=len(seed_minors),
        output_weights=[list(w) for w in weights], stages=[], unique_aggregate_forms=0,
        cases=0, status_census={}, seeded_wire_words_checked=0, enumerated_wire_words_checked=0,
        productive_geometry_cases=[], unresolved_height_spaces=[], proposal=None,
        catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='Two recovered/current0..3counts WITH repetition plus ONE known readout from THIS verified finite bank and ONE ANY centered integer-affine Boolean readout; free output phase; retirement3+. Not two simultaneously arbitrary readouts, all count bases or a uniform compiler.')
    atomic_json(output, report); search_started = time.monotonic(); deadline = search_started+seconds
    seen = set(); census = Counter(); stop = False
    for name, indices in (('current_counts', current), ('recovered_class_counts', representatives)):
        stage = dict(name=name, count_forms=len(indices), raw_profiles=0, unique_profiles=0,
            duplicates=0, cases=0, complete=False,
            declared_raw_profiles=2*len(indices)*(len(indices)+1)*len(wires))
        report['stages'].append(stage)
        for i, j in combinations_with_replacement(indices, 2):
            for count_flip in (0, 1):
                pair = tuple(a+b for a, b in zip(fields[i]['form'],
                    fields[j]['complement'] if count_flip else fields[j]['form']))
                pair_values = fields[i]['values']+(3-fields[j]['values'] if count_flip else fields[j]['values'])
                for wire_index, known_wire in enumerate(wires):
                    for known_flip in (0, 1):
                        if time.monotonic() >= deadline or len(seen) >= 100000:
                            stop = True; break
                        stage['raw_profiles'] += 1
                        raw = tuple(a+b for a, b in zip(pair,
                            known_wire['complement'] if known_flip else known_wire['form']))
                        form = min(raw, (7-raw[0], *[-v for v in raw[1:]]))
                        if form in seen:
                            stage['duplicates'] += 1; continue
                        seen.add(form); stage['unique_profiles'] += 1; report['unique_aggregate_forms'] = len(seen)
                        U = pair_values+(1-known_wire['values'] if known_flip else known_wire['values'])
                        if form != raw:
                            U = 7-U
                        for output_weights in weights:
                            if time.monotonic() >= deadline:
                                stop = True; break
                            shift = (sum(output_weights)-7)//2
                            result = root_geometry(ctx, U, output_weights, shift=shift, productive_only=True)
                            report['cases'] += 1; stage['cases'] += 1; census[result['status']] += 1
                            if result['status'] != 'exact_GF2_affine_space' or not result['productive_old_subsets']:
                                continue
                            record = dict(form=list(form), count_indices=[i, j], count_complement=count_flip,
                                known_wire_index=wire_index, known_wire_form=list(known_wire['form']),
                                known_wire_complement=known_flip, weights=list(output_weights), shift=shift,
                                geometry=result, seeded_words=0, enumerated_words=0, height_complete=False)
                            report['productive_geometry_cases'].append(record)
                            tested = set(); candidates = []
                            for low in seed_minors:
                                word = word_with_wire_minor(result, low, ctx['d'])
                                if word is not None and word not in tested and (word >> ctx['d']).bit_count() >= 3:
                                    tested.add(word); candidates.append((word, True))
                            if result['nullity'] <= 14:
                                all_words = [result['particular']]
                                for vector in result['nullspace']:
                                    all_words += [w ^ vector for w in tuple(all_words)]
                                all_words.sort(key=lambda w: (-(w >> ctx['d']).bit_count(), w))
                                candidates += [(w, False) for w in all_words if w not in tested and (w >> ctx['d']).bit_count() >= 3]
                            for word, seeded in candidates:
                                if time.monotonic() >= deadline or report['enumerated_wire_words_checked'] >= 100000:
                                    stop = True; break
                                key = 'seeded_words' if seeded else 'enumerated_words'
                                record[key] += 1
                                report['seeded_wire_words_checked' if seeded else 'enumerated_wire_words_checked'] += 1
                                found = root_witness(ctx, U, output_weights, word, shift=shift)
                                if found is None:
                                    continue
                                if not np.array_equal(A @ np.asarray(form, dtype=np.int64), U):
                                    raise ValueError('fast aggregate differs from independent integer affine replay')
                                total = np.asarray(form, dtype=np.int64)+np.asarray(found['wire_form'], dtype=np.int64)
                                total[0] += shift
                                if 2*total[0]+sum(total[1:]) != sum(output_weights)+1:
                                    raise ValueError('two-readout root lost complement center')
                                record['winner'] = dict(word=word, seeded=seeded, **found,
                                    root_form=list(map(int, total)))
                                report['proposal'] = propose(parent, payload, found['selected'], list(map(int, total)),
                                    output_weights, found['affine_delta'], words)
                                report['status'] = 'verified_two_readout_prototype_NEEDS_PORTABLE_certificate'
                                stop = True; break
                            record['height_complete'] = result['nullity'] <= 14 and not stop
                            if not record['height_complete'] and report['proposal'] is None:
                                report['unresolved_height_spaces'].append(record)
                            if stop:
                                break
                        if report['unique_aggregate_forms'] % 64 == 0:
                            report['status_census'] = dict(census); atomic_json(output, report)
                        if stop:
                            break
                    if stop:
                        break
                if stop:
                    break
            if stop:
                break
        stage['complete'] = not stop and stage['raw_profiles'] == stage['declared_raw_profiles']
        report['status_census'] = dict(census); atomic_json(output, report)
        if stop:
            break
    report['complete'] = (len(report['stages']) == 2 and all(s['complete'] for s in report['stages'])
                          and not report['unresolved_height_spaces'])
    if report['proposal'] is None:
        report['status'] = ('exact_THIS_two_readout_finite_grammar_exhausted' if report['complete']
                           else 'bounded_two_readout_scout_unresolved_NOT_infeasibility')
    report.update(status_census=dict(census), seconds=time.monotonic()-started,
                  scout_seconds=time.monotonic()-search_started)
    atomic_json(output, report)
    print('TWO_READOUT_SCOUT', modulus, report['status'], 'profiles', len(seen), 'cases', report['cases'],
          'census', dict(census), 'productive', len(report['productive_geometry_cases']),
          'seeds', report['seeded_wire_words_checked'], 'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--modulus', type=int, required=True)
    p.add_argument('--output', type=Path, required=True); p.add_argument('--seconds', type=float, default=120)
    a = p.parse_args(); run(a.output.resolve(), a.modulus, a.seconds)

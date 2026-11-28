"""Two known counts + ANY centered affine ternary readout, then exact heights.

The ternary form is consumed directly by a nonnegative root; it is not an
extra physical coordinate or a presumed sum of two Boolean readouts.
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
from compiler.ternary_readout_geometry import context, geometry, fit, witness, replay_exclusion
from compiler.weighted_count_wire_completion import two_readout_root_weights
from compiler.integer_count_range import prepare
from compiler.zero_chart_dyadic_lift import chart
from scripts.scan_non_dyadic_count_packets import propose
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    verify_shared_leaf_certificate, inverse_leaf_fingerprint)


def run(output, modulus, seconds, basis='current'):
    if (output.exists() or modulus not in (16384, 32768) or not 20 <= seconds <= 180
            or basis not in ('current', 'classes', 'all')
            or sha(SHARED_CATALOG) != 'd9d876093f39b856e520ebd5c5416789ce2351b942a23b83a45e12defbfcd796'):
        raise ValueError('fresh bounded source-pinned ternary-readout scout required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 32
            or any(int(s.get(k, 0)) for s in suites for k in ('errors', 'failures', 'skipped'))):
        raise ValueError('all32 exact signed/parity/consistency controls must pass')
    started = time.monotonic(); leaf = compile_shared_inverse_leaf(modulus)
    payload = leaf['affine_port_lift']; parent = copy.deepcopy(payload['parent'])
    parent['verification'] = verify_shared_leaf_certificate(parent)
    zeros, columns, _ = chart(parent); n = parent['variables']; words = np.asarray(zeros, dtype=np.uint64)
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B)); full = (1 << len(B))-1
    forms = [tuple(f) for f in payload['forms']]; old_count = len(forms)
    values = [A @ np.asarray(f, dtype=np.int64) for f in forms]
    if any(2*f[0]+sum(f[1:]) != 3 for f in forms) or any(np.any((v < 0) | (v > 3)) for v in values):
        raise ValueError('current centered count forms failed complete-parent replay')
    old = np.column_stack([v//2 for v in values])
    if len(BinarySpan((full, *columns, *(bit_column(v) for v in old.T))).basis) != n+1+len(forms):
        raise ValueError('full affine/old-state independence required')
    ctx = context(prepare(B), old)
    source_hashes = {}
    if basis != 'current':
        source = ROOT/f'research_results/compact_campaign_20261001/round2138/recovered{modulus}.json'
        saved = json.loads(source.read_bytes())
        if (saved['source_fingerprint'] != inverse_leaf_fingerprint(leaf)
                or saved['parent_fingerprint'] != inverse_leaf_fingerprint(parent)):
            raise ValueError('recovered count labels belong to a different actual parent/leaf')
        source_hashes[str(source.relative_to(ROOT))] = sha(source)
        canonical = lambda f: min(tuple(f), (3-f[0], *[-v for v in f[1:]]))
        current_keys = {canonical(f) for f in forms}; fields = {}; groups = {}
        affine = BinarySpan((full, *columns))
        for item in saved['count_bank']:
            form = tuple(item['form'])
            if (len(form) != n+1 or any(type(v) is not int for v in form)
                    or sum(map(abs, form)) >= 2**20 or 2*form[0]+sum(form[1:]) != 3):
                raise ValueError('bounded centered recovered count required')
            v = A @ np.asarray(form, dtype=np.int64)
            if np.any((v < 0) | (v > 3)) or canonical(form) != form:
                raise ValueError('recovered count failed full range/canonical replay')
            fields[form] = True
            groups.setdefault(affine.reduce(bit_column(v//2))[0], []).append(form)
        if not 3 <= len(fields) <= 128 or not current_keys <= fields.keys():
            raise ValueError('bounded recovered bank containing actual current counts required')
        score = lambda f: (max(map(abs, f)), sum(map(abs, f)), f)
        forms = (sorted({*current_keys, *(min(g, key=score) for g in groups.values())}, key=score)
                 if basis == 'classes' else sorted(fields, key=score))
    recipes = {}
    for i, j in combinations_with_replacement(range(len(forms)), 2):
        for flip in (0, 1):
            other = forms[j] if not flip else (3-forms[j][0], *[-v for v in forms[j][1:]])
            total = tuple(a+b for a, b in zip(forms[i], other))
            key = min(total, (6-total[0], *[-v for v in total[1:]]))
            recipes.setdefault(key, dict(count_indices=[i, j], second_complement=flip))
    report = dict(status='ternary_readout_scout_running', modulus=modulus,
        source_catalog_sha256=sha(SHARED_CATALOG), source_fingerprint=inverse_leaf_fingerprint(leaf),
        parent_fingerprint=inverse_leaf_fingerprint(parent), complete_parent_rows=len(B),
        physical_parent_variables=n, lifted_search_variables=ctx['lifted_variables'],
        current_count_forms=old_count, candidate_count_forms=len(forms), count_basis=basis,
        recovered_sources_sha256=source_hashes,
        declared_geometry_cases=len(recipes)*len(two_readout_root_weights()),
        geometry_cases_checked=0, status_census={}, cases=[], consistency_attempts=0,
        proposal=None, catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='Two0..3count forms from THIS declared basis, all multisets/orientations modulo exact complement; ANY centered integer-affine ternary readout, free affine phase, reviewed two-output roots and3+ old retirement. Not all count bases or arbitrary separators. A lifted-space survivor is NOT a Boolean/count witness.')
    atomic_json(output, report); search_started = time.monotonic(); deadline = search_started+seconds
    census_deadline = search_started+.75*seconds; census = Counter(); candidates = []; stop = False
    weights = sorted(two_readout_root_weights(), key=lambda w: (w[0]*w[1], w))
    for form, recipe in sorted(recipes.items(), key=lambda item: (max(map(abs, item[0])), sum(map(abs, item[0])), item[0])):
        U = A @ np.asarray(form, dtype=np.int64)
        for output_weights in weights:
            if time.monotonic() >= census_deadline:
                stop = True; break
            result = geometry(ctx, U, output_weights)
            record = dict(form=list(form), **recipe, weights=list(output_weights), geometry=result)
            report['cases'].append(record); report['geometry_cases_checked'] += 1
            census[result['status']] += 1
            if result['status'] == 'exact_GF2_affine_space':
                candidates.append((record, U))
            if report['geometry_cases_checked'] % 128 == 0:
                report['status_census'] = dict(census); atomic_json(output, report)
        if stop:
            break
    report['geometry_census_complete'] = report['geometry_cases_checked'] == report['declared_geometry_cases']
    report['lifted_survivors'] = len(candidates)
    candidates.sort(key=lambda item: (item[0]['geometry']['nullity'],
        -max(s.bit_count() for s in item[0]['geometry']['productive_old_subsets']),
        max(map(abs, item[0]['form'])), sum(map(abs, item[0]['form'])), item[0]['weights']))
    for record, U in candidates:
        if time.monotonic() >= deadline or report['consistency_attempts'] >= 32:
            break
        left = deadline-time.monotonic()
        if left < .1:
            break
        result = fit(ctx, U, tuple(record['weights']), record['geometry'], seconds=min(4, left), certify_unsat=True)
        record['consistency'] = result; report['consistency_attempts'] += 1
        if result['status'] == 'exact_ternary_consistency_excluded':
            result['rebuilt_source_independent_RUP'] = replay_exclusion(ctx, U, tuple(record['weights']), result)
        if result['witness'] is not None:
            found = result['witness']
            if witness(ctx, U, tuple(record['weights']), result['lifted_word']) != found:
                raise ValueError('ternary consistency witness changed on independent replay')
            total = np.asarray(record['form'], dtype=np.int64)+np.asarray(found['ternary_form'], dtype=np.int64)
            total[0] += (sum(record['weights'])-7)//2
            if 2*total[0]+sum(total[1:]) != sum(record['weights'])+1:
                raise ValueError('direct ternary root lost required center')
            record['winning_root_form'] = list(map(int, total))
            report['proposal'] = propose(parent, payload, found['selected'], list(map(int, total)),
                tuple(record['weights']), found['affine_delta'], words)
            report['status'] = 'verified_direct_ternary_readout_prototype_NEEDS_PORTABLE_certificate'
        report['status_census'] = dict(census); atomic_json(output, report)
        if report['proposal'] is not None:
            break
    report['complete_exclusion'] = (report['geometry_census_complete'] and all(
        c.get('consistency', {}).get('status') == 'exact_ternary_consistency_excluded' for c, _u in candidates))
    if report['proposal'] is None:
        report['status'] = ('exact_THIS_ternary_readout_grammar_excluded_by_relaxation'
            if report['complete_exclusion'] else 'bounded_ternary_readout_scout_unresolved_NOT_infeasibility')
    report.update(status_census=dict(census), seconds=time.monotonic()-started,
                  scout_seconds=time.monotonic()-search_started)
    atomic_json(output, report)
    print('TERNARY_READOUT_SCOUT', modulus, report['status'], 'cases', report['geometry_cases_checked'],
          report['declared_geometry_cases'], 'census', dict(census), 'survivors', len(candidates),
          'fits', report['consistency_attempts'], 'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--modulus', type=int, required=True)
    p.add_argument('--output', type=Path, required=True); p.add_argument('--seconds', type=float, default=120)
    p.add_argument('--basis', choices=('current', 'classes', 'all'), default='current')
    a = p.parse_args(); run(a.output.resolve(), a.modulus, a.seconds, a.basis)

"""Four CURRENT counts + ANY affine readout -> three binary output ports.

The centered root is P(U+w+1-2a-4b-8c). U is a sum of four oriented
0..3 counts, so every input has a unique binary zero code. Retiring4+
old one-output cells saves actual physical ports. Feasibility comes first.
"""
from pathlib import Path
from itertools import combinations_with_replacement
from collections import Counter
import argparse
import copy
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
from scripts.scan_non_dyadic_count_packets import propose
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    verify_shared_leaf_certificate, inverse_leaf_fingerprint)


def run(output, modulus):
    if (output.exists() or modulus not in (16384, 32768)
            or sha(SHARED_CATALOG) != 'd9d876093f39b856e520ebd5c5416789ce2351b942a23b83a45e12defbfcd796'):
        raise ValueError('fresh source-bound four-count query required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 20
            or any(int(s.get(k, 0)) for s in suites for k in ('errors', 'failures', 'skipped'))):
        raise ValueError('all20 exact scalar/GF2 controls must pass')
    started = time.monotonic(); leaf = compile_shared_inverse_leaf(modulus)
    payload = leaf['affine_port_lift']; parent = copy.deepcopy(payload['parent'])
    parent['verification'] = verify_shared_leaf_certificate(parent)
    zeros, columns, _ = chart(parent); n = parent['variables']; words = np.asarray(zeros, dtype=np.uint64)
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B)); full = (1 << len(B))-1
    forms = [tuple(f) for f in payload['forms']]
    values = [A @ np.asarray(f, dtype=np.int64) for f in forms]
    if any(2*f[0]+sum(f[1:]) != 3 for f in forms) or any(np.any((v < 0) | (v > 3)) for v in values):
        raise ValueError('current integer counts failed complete-parent range/center replay')
    old = np.column_stack([v//2 for v in values])
    if len(BinarySpan((full, *columns, *(bit_column(v) for v in old.T))).basis) != n+1+len(forms):
        raise ValueError('full affine/old-state independence required')
    ctx = completion_context(prepare(B), old)
    oriented = [f if not flip else (3-f[0], *[-v for v in f[1:]]) for f in forms for flip in (0, 1)]
    recipes = {}
    for picks in combinations_with_replacement(range(len(oriented)), 4):
        total = tuple(sum(oriented[j][i] for j in picks) for i in range(n+1))
        key = min(total, (12-total[0], *[-v for v in total[1:]]))
        recipes.setdefault(key, picks)
    report = dict(status='four_count_three_output_scout_running', modulus=modulus,
        source_catalog_sha256=sha(SHARED_CATALOG), source_fingerprint=inverse_leaf_fingerprint(leaf),
        parent_fingerprint=inverse_leaf_fingerprint(parent), complete_parent_rows=len(B),
        current_count_forms=len(forms), declared_recipe_classes=len(recipes), recipes_checked=0,
        status_census={}, height_words_checked=0, unresolved_height_spaces=[], interesting_cases=[],
        proposal=None, catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='All four-count multisets from CURRENT0..3forms, all orientations modulo exact complement; ONE arbitrary centered integer-affine Boolean readout; rootweights2/4/8; retire4+ states. Not all recovered counts, other roots, multiple readouts or a universal compiler.')
    atomic_json(output, report); census = Counter(); search_started = time.monotonic(); deadline = search_started+60
    for form, picks in sorted(recipes.items(), key=lambda item: (max(map(abs, item[0])), sum(map(abs, item[0])), item[0])):
        if time.monotonic() >= deadline or report['proposal'] is not None:
            break
        U = A @ np.asarray(form, dtype=np.int64)
        if np.any((U < 0) | (U > 12)):
            raise ValueError('four-count total failed its proved range')
        result = root_geometry(ctx, U, (2, 4, 8), shift=1, productive_only=True)
        report['recipes_checked'] += 1; census[result['status']] += 1
        if result['status'] == 'exact_GF2_affine_space' and result['productive_old_subsets']:
            record = dict(total_form=list(form), oriented_count_indices=list(picks), geometry=result)
            report['interesting_cases'].append(record)
            if result['nullity'] > 14:
                report['unresolved_height_spaces'].append(record)
            else:
                candidates = [result['particular']]
                for vector in result['nullspace']:
                    candidates += [word ^ vector for word in tuple(candidates)]
                candidates.sort(key=lambda w: (-(w >> ctx['d']).bit_count(), w))
                for word in candidates:
                    if time.monotonic() >= deadline or report['height_words_checked'] >= 100000:
                        report['unresolved_height_spaces'].append(record); break
                    if (word >> ctx['d']).bit_count() < 4:
                        continue
                    report['height_words_checked'] += 1
                    found = root_witness(ctx, U, (2, 4, 8), word, shift=1)
                    if found is None:
                        continue
                    total = np.asarray(form, dtype=np.int64)+np.asarray(found['wire_form'], dtype=np.int64)
                    total[0] += 1
                    if 2*total[0]+sum(total[1:]) != 15:
                        raise ValueError('three-output root lost complement center')
                    record['winner'] = dict(word=word, **found, root_form=list(map(int, total)))
                    report['proposal'] = propose(parent, payload, found['selected'], list(map(int, total)),
                        (2, 4, 8), found['affine_delta'], words)
                    report['status'] = 'verified_four_count_three_output_prototype_NEEDS_PORTABLE_certificate'
                    break
        if report['recipes_checked'] % 64 == 0:
            report['status_census'] = dict(census); atomic_json(output, report)
    report['complete'] = report['recipes_checked'] == len(recipes) and not report['unresolved_height_spaces']
    if report['proposal'] is None:
        report['status'] = ('exact_THIS_four_count_one_wire_counter_grammar_exhausted' if report['complete']
                           else 'bounded_four_count_counter_scout_unresolved_NOT_infeasibility')
    report.update(status_census=dict(census), seconds=time.monotonic()-started,
                  scout_seconds=time.monotonic()-search_started)
    atomic_json(output, report)
    print('FOUR_COUNT_COUNTER_SCOUT', modulus, report['status'], 'recipes', report['recipes_checked'], len(recipes),
          'census', dict(census), 'height', report['height_words_checked'], 'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--modulus', type=int, required=True)
    p.add_argument('--output', type=Path, required=True); a = p.parse_args(); run(a.output.resolve(), a.modulus)

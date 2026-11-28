"""Exact finite geometry first, then persistent range labels for targeted masks."""
from pathlib import Path
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.variant_count_source import load, EXPECTED
from scripts.probe_characteristic_odd_triple import odd_mask
from scripts.compose_count_discovery import admit_private, materialize
from compiler.characteristic_odd_triple import prepare
from compiler.count_mask_span_cover import price, price_with_bank, verified_forms_cover
from compiler.count_mask_orbit import orthogonal_mask_orbit
from compiler.symbolic_count_range_oracle import SymbolicCountRangeOracle
from compiler.integer_count_range import prepare as prepare_range
from compiler.count_bank_coefficient_selection import prepare as prepare_selection, solve as select
from compiler.general_count_dyadic_lift import construct, attach
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint, shared_leaf_rank, metrics


def canonical(form):
    return min(tuple(form), (3-form[0], *[-v for v in form[1:]]))


def form_score(form):
    return max(map(abs, form)), sum(map(abs, form)), form


def run(output):
    import gurobipy as gp
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG) != EXPECTED
            or sum(int(s.get('tests', 0)) for s in suites) != 15
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('fresh source and all15exact finite-cover/orbit/range controls required')
    started = time.monotonic()
    state = load()
    base_forms = [list(f['form']) for f in state['fields']]
    g = prepare(state['B'], state['carry'], base_forms, retained=3)
    masks = [odd_mask(f) for f in state['payload']['forms']]
    report = dict(status='finite_mask_geometry_running', source_catalog_sha256=EXPECTED,
        source_fingerprint=inverse_leaf_fingerprint(state['leaf']), parent_fingerprint=inverse_leaf_fingerprint(state['parent']),
        source_files_sha256=state['source_hashes'], pure_span=None, bank_union=None,
        controls=[], range_queries=[], legal_frame_points=[], coefficient_chunks=[], useful_candidate=None,
        catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='ALL63nonzero current-six-mask XORs for geometry; existing31classes+all32ODDspan masks for union geometry. '
              'Range labels are checked for26unseenoddmasks,notall2**35physicalmasks. '
              'Existing bank outside the six-mask span is retained; even-mask geometry does not assume centered counts.')
    atomic_json(output, report)
    t = time.monotonic()
    report['pure_span'] = price(g, masks)
    report['bank_union'] = price_with_bank(g, masks)
    report['geometry_seconds'] = time.monotonic()-t
    report['status'] = 'finite_geometry_priced_integer_ranges_running'
    atomic_json(output, report)
    print('FINITE_GEOMETRY', report['pure_span']['unrestricted'].get('minimum'),
          report['pure_span']['odd_only'].get('minimum'), report['bank_union'].get('minimum'), flush=True)
    orbit = orthogonal_mask_orbit(masks)
    by_mask = {}
    pool = {canonical(f) for f in base_forms}
    for f in pool:
        by_mask.setdefault(odd_mask(f), []).append(f)
    priority = []
    union = report['bank_union']
    for i, code in enumerate(union['generators']):
        if union['word'] is not None and union['word'] >> i & 1:
            a = next(a for a in union['aliases'] if a['code'] == code)
            if not a['bank_indices']:
                priority.extend(a['masks'])
    priority.extend(sorted(orbit['masks'], key=lambda a:(a.bit_count(), a)))
    queue = [m for m in dict.fromkeys(priority) if m not in by_mask]
    report['declared_new_mask_queries'] = len(queue)
    problem = prepare_range(state['B'])
    with SymbolicCountRangeOracle(problem) as oracle:
        for index in (0, 3, 5):
            mask = masks[index]
            r = oracle.solve(tuple(mask >> i & 1 for i in range(state['n'])), seconds=5, proof_seconds=.5)
            report['controls'].append(dict(mask=mask, result=r, reference_form_NOT_seeded=True))
            if r['form'] is not None:
                f = canonical(r['form'])
                pool.add(f)
                by_mask.setdefault(mask, []).append(f)
            atomic_json(output, report)
        if not all(c['result']['form'] is not None for c in report['controls']):
            report.update(status='finite_actual_range_control_unresolved_FRONTIER_SKIPPED', seconds=time.monotonic()-started)
            atomic_json(output, report)
            return
        t = time.monotonic()
        for mask in queue:
            remaining = 70-(time.monotonic()-t)
            if remaining < .1:
                break
            r = oracle.solve(tuple(mask >> i & 1 for i in range(state['n'])), seconds=min(3, remaining), proof_seconds=.5)
            report['range_queries'].append(dict(mask=mask, result=r))
            if r['form'] is not None:
                f = canonical(r['form'])
                pool.add(f)
                by_mask.setdefault(mask, []).append(f)
            atomic_json(output, report)
        report['range_grammar_complete'] = len(report['range_queries']) == len(queue)
    positive = verified_forms_cover(g, [list(f) for f in pool])
    report['verified_positive_cover'] = positive
    atomic_json(output, report)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        if positive['point'] and positive['minimum'] <= 5:
            admit_private(report, positive['point'], positive['point']['count_forms'], state, env, output)
        else:
            # Keep actual range-valid alternative frame recipes. These are
            # NOT admitted parents until their portable proof is replayed.
            for frame in orbit['frames']:
                if not all(m in by_mask for m in frame):
                    continue
                forms = [list(min(by_mask[m], key=form_score)) for m in frame]
                cover = verified_forms_cover(g, forms)
                if cover['point'] is None:
                    raise ValueError('integer-labelable Gram-equivalent frame lost the original carry')
                p = cover['point']
                raw = attach(state['parent'], construct(state['parent'], p['count_forms'], p['phase']))
                report['legal_frame_points'].append(dict(masks=frame, point=p, metrics=metrics(raw),
                    full_integer_range_and_carry_verified=True, portable_parent_proof_STILL_required=True))
            original = {canonical(f) for f in base_forms}
            additions = sorted(pool-original, key=form_score)
            report['new_positive_forms'] = [list(f) for f in additions]
            best = None
            # Preserve all119original energy variants in every chunk. A full
            # union >128 gets explicitly limited coefficient windows, never
            # an incorrect global-optimality label.
            chunks = [additions[i:i+9] for i in range(0, len(additions), 9)] or [[]]
            for chunk in chunks:
                p = prepare_selection(state['B'], state['carry'], [*base_forms, *[list(f) for f in chunk]], state['parent']['coefficients'])
                result = select(p, env, seconds=12)
                spec = result['point']
                raw = attach(state['parent'], construct(state['parent'], spec['forms'], spec['phase']))
                report['coefficient_chunks'].append(dict(new_forms=[list(f) for f in chunk], result=result,
                    raw_metrics=metrics(raw), optimality_scope='THIS119+atmost9formwindowONLY'))
                if best is None or shared_leaf_rank(raw) < shared_leaf_rank(best[0]):
                    best = raw, spec
                atomic_json(output, report)
            point, census = materialize(state['parent'], best[1]['forms'], best[1]['phase'])
            path = output.parent/'coefficient_candidate.json'
            atomic_json(path, point)
            report['coefficient_candidate'] = dict(path=path.relative_to(ROOT).as_posix(), fingerprint=inverse_leaf_fingerprint(point),
                variables=point['variables'], metrics=metrics(point), gauge_census=census,
                public_typed_proof_verified=True)
            if shared_leaf_rank(point) < shared_leaf_rank(state['leaf']):
                report['useful_candidate'] = dict(report['coefficient_candidate'], independent_admission_STILL_required=True)
    report.update(status=('VERIFIED_finite_mask_span_gain_NEEDS_independent_admission' if report['useful_candidate'] else
                          'finite_mask_family_measured_NO_catalog_gain_NOT_global_exclusion'), seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('FINITE_MASK_SPAN', report['status'], 'frames', len(report['legal_frame_points']), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output.resolve())

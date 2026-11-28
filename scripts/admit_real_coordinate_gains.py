"""Independently stage compact real-coordinate leaves, retaining low-Q options.

Coordinate projections establish arithmetic coverage, NOT a quadratic energy
restriction. Replay that arithmetic provenance and both full-cube oracles
before publication. Historical source epochs are never rewritten.
"""
from pathlib import Path
import argparse
import copy
import json
import shutil
import sys
import time
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.rational_boolean_coordinates import project
from scripts.audit_partial_alias_candidate import gray_audit
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart
from scripts.promote_round244_1024 import shared_summary
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.refreshed_count_source import EXPECTED, CURRENT_FP
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, compile_shared_inverse_leaf, inverse_leaf_fingerprint,
    metrics, quotient_candidate, shared_leaf_rank, verify_shared_leaf,
)

PROTECTED = (
    'qubo_mod_n_eq_k.json', 'qubo_mod_n_eq_k.txt',
    'qubo_mod_n_eq_k_maxQ2.json', 'qubo_mod_n_eq_k_maxQ2.txt',
    'qubo_mod_n_eq_k_shared_maxQ2.json', 'qubo_mod_n_eq_k_shared_maxQ2.txt',
    'qubo_mod_n_eq_k_valuation_recipes.json', 'qubo_mod_n_eq_k_valuation_recipes.txt',
)


def audit(point):
    vector = verify_shared_leaf(point)
    scalar = gray_audit(point)
    if (scalar['all_zero_words'] != vector['all_zero_words']
            or scalar['unit_pairs'] != vector['unit_pairs']
            or scalar['minimum_invalid_energy'] != vector['invalid_semantic_gap']):
        raise ValueError('independent scalar/native complete cubes disagree')
    return vector, scalar


def frontier(points):
    """All explicit-cap winners, including the variable-first default."""
    winners = {}
    for cap in sorted({metrics(p)['maxQ'] for p in points}):
        point = min((p for p in points if metrics(p)['maxQ'] <= cap), key=shared_leaf_rank)
        winners[inverse_leaf_fingerprint(point)] = point
    return sorted(winners.values(), key=shared_leaf_rank)


def completed_controls(directory):
    summary = json.loads((directory/'campaign_summary.json').read_bytes())
    if (summary['status'] != 'complete' or summary['unstarted_jobs']
            or any(j['returncode'] for j in summary['jobs'])
            or summary['limits']['memory.max'] != str(5*2**30)
            or summary['limits']['memory.swap.max'] != '0'
            or len(summary['affinity']) > 2):
        raise ValueError('terminal successful bounded campaign required')
    for filename, minimum in (('controls.xml', 9), ('full_regression.xml', 1249)):
        suites = list(ET.parse(directory/filename).getroot().iter('testsuite'))
        if (sum(int(s.get('tests', 0)) for s in suites) < minimum
                or any(int(s.get(k, 0)) for s in suites for k in ('errors', 'failures', 'skipped'))):
            raise ValueError('complete zero-failure controls/regression required')


def replay_projection(point, baseline, proposal_data):
    proposal = point['source_coordinate_proposal']
    if proposal['source_fingerprint'] != inverse_leaf_fingerprint(baseline):
        raise ValueError('arithmetic projection parent changed')
    matches = [p for p in proposal_data['proposals']
               if p['canonical_chart_id'] == proposal['canonical_chart_id']]
    if len(matches) != 1 or matches[0] != proposal:
        raise ValueError('proposal is not the archived complete-census coordinate proposal')
    form = dict(numerator=proposal['root_numerator'], denominator=proposal['root_denominator'])
    reconstructed = project(baseline, baseline['verification']['all_zero_words'], form)
    if not any(all(p[k] == v for k, v in q.items()) for p in [proposal] for q in reconstructed):
        raise ValueError('exact projection formula did not reproduce the proposal')
    chart = canonical_medium_chart(proposal)
    for key in ('modulus', 'target', 'variables', 'auxiliary_bits', 'left_offset', 'right_offset'):
        if point[key] != chart[key]:
            raise ValueError('separator changed the canonical decoder')
    for key in ('left_weights', 'right_weights', 'mapped_source_zero_words'):
        if list(point[key]) != list(chart[key]):
            raise ValueError('separator changed canonical weights or required zero chart')
    if point.get('selected_complement_gauge_word'):
        raise ValueError('new complemented chart requires explicit provenance replay')
    return dict(source_parent_fingerprint=inverse_leaf_fingerprint(baseline),
                complete_parent_units=baseline['verification']['unit_pairs'],
                removed_pair=proposal['removed_pair'], root_numerator=proposal['root_numerator'],
                root_denominator=proposal['root_denominator'], original_decoded_pairs_preserved=True,
                source_polynomial_restriction_claimed=False)


def stage(source, output, reviewed):
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED or not reviewed:
        raise ValueError('fresh reviewed source epoch and admission destination required')
    completed_controls(source.parent)
    started = time.monotonic()
    result = json.loads(source.read_bytes())
    proposals_path = ROOT/'research_results/compact_campaign_20261001/round2428/real_Boolean.json'
    proposals = json.loads(proposals_path.read_bytes())
    if (result['status'] != 'verified_minimax_coordinate_points_NEED_admission'
            or result['source_catalog_sha256'] != EXPECTED
            or proposals['source_catalog_sha256'] != EXPECTED
            or proposals['legacy_source_sha256'] != sha(DEFAULT_MODULAR_CACHE)):
        raise ValueError('source-bound terminal integer candidates and unchanged legacy parents required')
    payload = json.loads(SHARED_CATALOG.read_bytes())
    prior = copy.deepcopy(payload)
    protected = {name: sha(SHARED_CATALOG.with_name(name)) for name in PROTECTED}
    cache = load_modular_cache()
    report = dict(status='real_coordinate_admission_running', source_catalog_sha256=EXPECTED,
        source_TXT_sha256=sha(SHARED_CATALOG.with_suffix('.txt')), source_campaign=source.relative_to(ROOT).as_posix(),
        source_campaign_sha256=sha(source), source_proposals_sha256=sha(proposals_path), records=[])
    selected = {p['modulus']: p for p in payload['entries']}
    variants = list(payload.get('coefficient_frontier_variants', []))
    for modulus, (variables, maxQ) in reviewed.items():
        row = result['best_private_by_modulus'][str(modulus)]
        path = ROOT/row['path']
        point = json.loads(path.read_bytes())
        if (inverse_leaf_fingerprint(point) != row['fingerprint'] or point['modulus'] != modulus
                or (point['variables'], metrics(point)['maxQ']) != (variables, maxQ)
                or point['auxiliary_bits']):
            raise ValueError('explicitly reviewed candidate identity, width or coefficient cap changed')
        baseline = quotient_candidate(modulus, cache[modulus, 1, False])
        baseline['verification'], baseline['independent_scalar_audit'] = audit(baseline)
        baseline['metrics'] = metrics(baseline)
        baseline.update(source_campaign=DEFAULT_MODULAR_CACHE.relative_to(ROOT).as_posix(),
            source_campaign_sha256=sha(DEFAULT_MODULAR_CACHE),
            construction_type='independently verified forced-alias quotient of legacy disjoint leaf',
            global_minimality_proved=False, global_coefficient_minimality_proved=False)
        ancestry = replay_projection(point, baseline, proposals)
        point['verification'], point['independent_scalar_audit'] = audit(point)
        point['metrics'] = metrics(point)
        if not set(point['mapped_source_zero_words']) <= set(point['verification']['all_zero_words']):
            raise ValueError('required complete mapped unit witnesses were lost')
        old = selected.get(modulus, baseline)
        if not shared_leaf_rank(point) < shared_leaf_rank(old):
            raise ValueError('no strict variable-first gain')
        for change in ('energy', 'decoder'):
            bad = copy.deepcopy(point)
            if change == 'energy':
                bad['coefficients'][-1] += 1
            else:
                bad['right_offset'] = (bad['right_offset']+1) % modulus
            try:
                verify_shared_leaf(bad)
            except ValueError:
                pass
            else:
                raise ValueError('material mutation control was not rejected')
        point.update(source_campaign=source.relative_to(ROOT).as_posix(), source_campaign_sha256=sha(source),
            independent_admission_receipt=output.relative_to(ROOT).as_posix(),
            coordinate_projection_is_NOT_a_quadratic_energy_restriction=True,
            source_polynomial_restriction_claimed=False, global_minimality_proved=False,
            global_coefficient_minimality_proved=False, uniform_linear_recurrence_proved=False)
        pool = [point, baseline, *([old] if modulus in selected else []),
                *[p for p in variants if p['modulus'] == modulus]]
        options = frontier(pool)
        selected[modulus] = point
        variants = [p for p in variants if p['modulus'] != modulus]
        for option in options:
            if inverse_leaf_fingerprint(option) == inverse_leaf_fingerprint(point):
                continue
            option = copy.deepcopy(option)
            option.update(coefficient_frontier_variant=True, selected_by_explicit_coefficient_cap_only=True)
            variants.append(option)
        report['records'].append(dict(modulus=modulus, candidate_fingerprint=inverse_leaf_fingerprint(point),
            old_fingerprint=inverse_leaf_fingerprint(old), old_variables=old['variables'], new_variables=variables,
            old_metrics=metrics(old), new_metrics=metrics(point), full_native_assignments=1 << variables,
            full_scalar_assignments=point['independent_scalar_audit']['assignments'],
            unit_pairs=point['verification']['unit_pairs'], mutation_controls_passed=2, ancestry=ancestry,
            retained_cap_frontier=[dict(fingerprint=inverse_leaf_fingerprint(p), variables=p['variables'],
                                       maxQ=metrics(p)['maxQ']) for p in options]))
    payload['entries'] = [selected[m] for m in sorted(selected)]
    # Preserve historical unrelated frontier order as well as every object.
    # Newly admitted alternatives are appended; do not gratuitously sort old
    # populations during an otherwise local publication transaction.
    payload['coefficient_frontier_variants'] = variants
    payload.setdefault('subsequent_verified_promotions', []).append(dict(
        construction='complete_real_affine_Boolean_wire_projection_then_new_integer_quadratic_separator',
        receipt=output.relative_to(ROOT).as_posix(), moduli=sorted(reviewed), uniform_linear_recurrence_proved=False))
    unrelated = lambda data: [p for p in data['entries'] if p['modulus'] not in reviewed]
    other_variants = lambda data: [p for p in data.get('coefficient_frontier_variants', []) if p['modulus'] not in reviewed]
    if (unrelated(payload) != unrelated(prior) or other_variants(payload) != other_variants(prior)
            or payload.get('binary_controller_variants') != prior.get('binary_controller_variants')
            or inverse_leaf_fingerprint(selected[32768]) != CURRENT_FP):
        raise ValueError('unrelated primary, variant or dyadic frontier changed')
    staged = output.parent/'staged'/SHARED_CATALOG.name
    staged.parent.mkdir(parents=True, exist_ok=False)
    atomic_json(staged, payload)
    atomic_text(staged.with_suffix('.txt'), shared_summary(payload))
    for row in report['records']:
        modulus = row['modulus']
        loaded = compile_shared_inverse_leaf(modulus, path=staged)
        if inverse_leaf_fingerprint(loaded) != row['candidate_fingerprint']:
            raise ValueError('default API did not select compact gain')
        for cap_point in row['retained_cap_frontier']:
            capped = compile_shared_inverse_leaf(modulus, path=staged, coefficient_cap=cap_point['maxQ'])
            if inverse_leaf_fingerprint(capped) != cap_point['fingerprint']:
                raise ValueError('explicit coefficient cap lost a retained frontier option')
        # Unit-target transport changes only one affine decoder, not Q.
        for target in range(1, modulus):
            scaled = compile_shared_inverse_leaf(modulus, target, path=staged)
            pairs = set()
            for word in scaled['verification']['all_zero_words']:
                a, b = [(scaled[s+'_offset']+sum(w*(word >> i & 1)
                         for i, w in enumerate(scaled[s+'_weights']))) % modulus for s in ('left', 'right')]
                if a*b % modulus != target:
                    raise ValueError('unit-target transport produced a false zero')
                pairs.add((a, b))
            if pairs != {(a, target*pow(a, -1, modulus) % modulus) for a in range(1, modulus)}:
                raise ValueError('unit-target transport lost complete coverage')
        row['staged_unit_targets_checked'] = modulus-1
    for suffix in ('.json', '.txt'):
        shutil.copy2(SHARED_CATALOG.with_suffix(suffix), output.parent/('catalog_before'+suffix))
    if protected != {name: sha(SHARED_CATALOG.with_name(name)) for name in PROTECTED}:
        raise ValueError('an unrelated catalog changed')
    report.update(status='independently_verified_real_coordinate_gains_staged',
        staged_catalog=staged.relative_to(ROOT).as_posix(), staged_JSON_sha256=sha(staged),
        staged_TXT_sha256=sha(staged.with_suffix('.txt')), unchanged_frontier_fingerprint=CURRENT_FP,
        eight_other_catalog_hashes_unchanged=protected, seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('REAL_COORDINATE_ADMITTED', [(r['modulus'], r['new_variables'], r['new_metrics']['maxQ']) for r in report['records']], flush=True)


def publish(receipt):
    r = json.loads(receipt.read_bytes())
    staged = ROOT/r['staged_catalog']
    if (r['status'] != 'independently_verified_real_coordinate_gains_staged'
            or sha(SHARED_CATALOG) != r['source_catalog_sha256']
            or sha(SHARED_CATALOG.with_suffix('.txt')) != r['source_TXT_sha256']
            or sha(staged) != r['staged_JSON_sha256'] or sha(staged.with_suffix('.txt')) != r['staged_TXT_sha256']):
        raise ValueError('reviewed source epoch or admitted material changed')
    protected = r['eight_other_catalog_hashes_unchanged']
    if protected != {name: sha(SHARED_CATALOG.with_name(name)) for name in protected}:
        raise ValueError('protected catalogs changed before publication')
    payload = json.loads(staged.read_bytes())
    for row in r['records']:
        point = next(p for p in payload['entries'] if p['modulus'] == row['modulus'])
        if inverse_leaf_fingerprint(point) != row['candidate_fingerprint']:
            raise ValueError('staged candidate fingerprint changed')
        audit(point)
    for suffix in ('.json', '.txt'):
        target = SHARED_CATALOG.with_suffix(suffix)
        temporary = target.with_suffix(suffix+'.real-coordinate.tmp')
        shutil.copyfile(staged.with_suffix(suffix), temporary)
        temporary.replace(target)
    if protected != {name: sha(SHARED_CATALOG.with_name(name)) for name in protected}:
        raise ValueError('protected catalogs changed during publication')
    atomic_json(receipt.parent/'publication.json', dict(
        status='independently_verified_real_coordinate_gains_published', JSON_sha256=sha(SHARED_CATALOG),
        TXT_sha256=sha(SHARED_CATALOG.with_suffix('.txt')), old_JSON_sha256=r['source_catalog_sha256'],
        records=r['records'], unchanged_frontier_fingerprint=CURRENT_FP,
        eight_other_catalog_hashes_unchanged=protected, admission_receipt_sha256=sha(receipt)))
    print('PUBLISHED_REAL_COORDINATE_GAINS', sha(SHARED_CATALOG), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--reviewed', nargs='+', help='Explicit modulus:variables:maxQ triples')
    parser.add_argument('--publish-receipt', type=Path)
    args = parser.parse_args()
    if args.publish_receipt:
        if args.source or args.output or args.reviewed:
            parser.error('publication is a separate admitted-receipt transaction')
        publish(args.publish_receipt.resolve())
    else:
        if not args.source or not args.output or not args.reviewed:
            parser.error('staging needs source, output and explicit reviewed triples')
        triples = [tuple(map(int, item.split(':'))) for item in args.reviewed]
        if (any(len(t) != 3 or min(t) < 1 for t in triples)
                or len({t[0] for t in triples}) != len(triples)):
            parser.error('unique positive modulus:variables:maxQ triples required')
        stage(args.source.resolve(), args.output.resolve(), {m: (v, q) for m, v, q in triples})

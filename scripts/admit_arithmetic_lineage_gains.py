"""Stage and publish useful independently verified arithmetic-lineage leaves.

The complete source job must have terminated successfully under its declared
resource ceiling. Reconstruct each seed and every coordinate arrow, then
audit final integer energies on the entire native cube with two oracles.
Composite targets are transported only through UNITS, never nonunits.
"""
from pathlib import Path
import argparse
import copy
import json
import math
import shutil
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.arithmetic_lineage_certificate import replay
from scripts.witness_orbit_refresh_source import EXPECTED, CURRENT_FP, validate_current_catalog
from scripts.admit_real_coordinate_gains import audit, frontier, PROTECTED
from scripts.admit_witness_orbit_gains import successful, require_current_zero_section
from scripts.preserve_real_coordinate_lowQ_option import disjoint_point
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.promote_round244_1024 import shared_summary
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.modular_cache import load_modular_cache, DEFAULT_MODULAR_CACHE
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, inverse_leaf_fingerprint, quotient_candidate,
    metrics, shared_leaf_rank, compile_shared_inverse_leaf, verify_shared_leaf)


def unit_targets(modulus):
    return [a for a in range(1, modulus) if math.gcd(a, modulus) == 1]


def stage(source, output, reviewed, epoch='witness_orbit'):
    if epoch=='witness_orbit': expected,validator=EXPECTED,validate_current_catalog
    elif epoch=='arithmetic_lineage':
        from scripts.arithmetic_lineage_refresh_source import EXPECTED as expected,validate_current_catalog as validator
    else: raise ValueError('explicit supported source epoch required')
    validator()
    if output.exists() or not reviewed or any(not 2 <= m <= 128 for m in reviewed):
        raise ValueError('fresh reviewed finite small-modulus admission required')
    successful(source.parent, 1302)
    data = json.loads(source.read_bytes())
    refining=data['status']=='new49_refinement_private_gains_NEED_admission'
    if (data['source_catalog_sha256'] != expected or data['status'] not in
            ('arithmetic_beam_private_gains_NEED_admission', 'signed_count_private_gains_NEED_admission',
             'new49_refinement_private_gains_NEED_admission')
            or not (data.get('all_declared_retirements_tested') and data.get('all_declared_orbit_moves_tested')
                    if refining else data['all_declared_final_charts_tested'])):
        raise ValueError('completed source-bound arithmetic campaign required')
    started = time.monotonic()
    ancestry_data=data;ancestry_path=source
    if refining:
        if any(r.get('kind')!='previously_unpolished_13port'for r in data['verified_candidates']):
            raise ValueError('new parent or mutated witness sections need a separate ancestry admission')
        ancestry_path=ROOT/'research_results/compact_campaign_20261001/round2472/beams.json'
        ancestry_data=json.loads(ancestry_path.read_bytes())
        if ancestry_data['source_catalog_sha256']!=EXPECTED:
            raise ValueError('original 14-port arithmetic ancestry epoch changed')
    parents = {r['modulus']: r['parent'] for r in ancestry_data.get('parents', ancestry_data.get('source_parents', []))}
    seeds = {r['id']: r['chart'] for r in ancestry_data['seeds']}
    payload = json.loads(SHARED_CATALOG.read_bytes()); prior = copy.deepcopy(payload)
    selected = {p['modulus']: p for p in payload['entries']}
    variants = copy.deepcopy(payload.get('coefficient_frontier_variants', []))
    protected = {name: sha(SHARED_CATALOG.with_name(name)) for name in PROTECTED}
    report = dict(status='arithmetic_lineage_independent_admission_running', source_catalog_sha256=expected,
                  source_TXT_sha256=sha(SHARED_CATALOG.with_suffix('.txt')),
                  source_campaign=source.relative_to(ROOT).as_posix(), source_campaign_sha256=sha(source),
                  ancestry_campaign=ancestry_path.relative_to(ROOT).as_posix(),ancestry_campaign_sha256=sha(ancestry_path),records=[])
    cache = load_modular_cache()
    if ancestry_data.get('legacy_source_sha256', sha(DEFAULT_MODULAR_CACHE)) != sha(DEFAULT_MODULAR_CACHE):
        raise ValueError('legacy native source changed')
    for m, (variables, maxQ) in reviewed.items():
        rows = [r for r in data['verified_candidates'] if r['modulus'] == m
                and r['variables'] == variables and r['metrics']['maxQ'] == maxQ]
        if len(rows) != 1:
            raise ValueError('unique explicitly reviewed source candidate required')
        row = rows[0]; point = json.loads((ROOT/row['path']).read_bytes())
        if (inverse_leaf_fingerprint(point) != row['fingerprint'] or point['auxiliary_bits']
                or point['modulus'] != m or (point['variables'], metrics(point)['maxQ']) != (variables, maxQ)):
            raise ValueError('reviewed integer candidate material changed')
        parent = copy.deepcopy(parents[m])
        baseline = quotient_candidate(m, cache[m, 1, False])
        if inverse_leaf_fingerprint(parent) != inverse_leaf_fingerprint(baseline):
            raise ValueError('archived native parent is not the pinned legacy decoder quotient')
        parent['verification'], parent['independent_scalar_audit'] = audit(parent)
        ancestry = replay(point, seeds[point['arithmetic_coordinate_seed_id']], parent)
        section = require_current_zero_section(point)
        point['verification'], point['independent_scalar_audit'] = audit(point)
        point['metrics'] = metrics(point)
        legacy = disjoint_point(m, cache[m, 1, False])
        legacy['verification'], legacy['independent_scalar_audit'] = audit(legacy)
        old = selected.get(m, legacy)
        if not shared_leaf_rank(point) < shared_leaf_rank(old):
            raise ValueError('not a strict useful variable-first gain')
        for change in ('energy', 'decoder'):
            bad = copy.deepcopy(point)
            if change == 'energy': bad['coefficients'][-1] += 1
            else: bad['right_offset'] = (bad['right_offset']+1) % m
            try: verify_shared_leaf(bad)
            except ValueError: pass
            else: raise ValueError('material mutation was not rejected')
        point.update(source_campaign=source.relative_to(ROOT).as_posix(), source_campaign_sha256=sha(source),
                     independent_admission_receipt=output.relative_to(ROOT).as_posix(),
                     source_polynomial_restriction_claimed=False, global_minimality_proved=False,
                     global_coefficient_minimality_proved=False, uniform_linear_recurrence_proved=False,
                     arithmetic_lineage_independently_replayed=True)
        options = frontier([point, old, legacy, *[p for p in variants if p['modulus'] == m]])
        selected[m] = point
        variants = [p for p in variants if p['modulus'] != m]
        for option in options:
            if inverse_leaf_fingerprint(option) == inverse_leaf_fingerprint(point): continue
            option = copy.deepcopy(option)
            option.update(coefficient_frontier_variant=True, selected_by_explicit_coefficient_cap_only=True)
            variants.append(option)
        report['records'].append(dict(modulus=m, candidate_fingerprint=inverse_leaf_fingerprint(point),
            old_fingerprint=inverse_leaf_fingerprint(old), old_variables=old['variables'], new_variables=variables,
            old_metrics=metrics(old), new_metrics=metrics(point), complete_native_assignments=1 << variables,
            complete_scalar_assignments=point['independent_scalar_audit']['assignments'],
            unit_pairs=point['verification']['unit_pairs'], mutation_controls_passed=2,
            arithmetic_coordinate_ancestry=ancestry, current_zero_section=section,
            retained_cap_frontier=[dict(fingerprint=inverse_leaf_fingerprint(p), variables=p['variables'],
                                       maxQ=metrics(p)['maxQ']) for p in options]))
    payload['entries'] = [selected[m] for m in sorted(selected)]
    payload['coefficient_frontier_variants'] = variants
    payload.setdefault('subsequent_verified_promotions', []).append(dict(
        construction='unit_complete_arithmetic_coordinate_lineage_then_new_integer_separator',
        receipt=output.relative_to(ROOT).as_posix(), moduli=sorted(reviewed), uniform_linear_recurrence_proved=False))
    unrelated = lambda p: [r for r in p['entries'] if r['modulus'] not in reviewed]
    other_variants = lambda p: [r for r in p.get('coefficient_frontier_variants', []) if r['modulus'] not in reviewed]
    if (unrelated(payload) != unrelated(prior) or other_variants(payload) != other_variants(prior)
            or payload.get('binary_controller_variants') != prior.get('binary_controller_variants')
            or inverse_leaf_fingerprint(selected[32768]) != CURRENT_FP):
        raise ValueError('unrelated catalog material changed')
    staged = output.parent/'staged'/SHARED_CATALOG.name
    staged.parent.mkdir(parents=True, exist_ok=False)
    atomic_json(staged, payload); atomic_text(staged.with_suffix('.txt'), shared_summary(payload))
    for row in report['records']:
        m = row['modulus']
        if inverse_leaf_fingerprint(compile_shared_inverse_leaf(m, path=staged)) != row['candidate_fingerprint']:
            raise ValueError('default API failed to select new compact leaf')
        for option in row['retained_cap_frontier']:
            if inverse_leaf_fingerprint(compile_shared_inverse_leaf(m, path=staged, coefficient_cap=option['maxQ'])) != option['fingerprint']:
                raise ValueError('explicit lower-coefficient fallback was lost')
        targets = unit_targets(m)
        for target in targets:
            point = compile_shared_inverse_leaf(m, target, path=staged); pairs = set()
            for w in point['verification']['all_zero_words']:
                a, b = [(point[s+'_offset']+sum(v*(w >> i & 1) for i,v in enumerate(point[s+'_weights']))) % m
                        for s in ('left', 'right')]
                if a*b % m != target: raise ValueError('transport produced an invalid zero')
                pairs.add((a,b))
            if pairs != {(a, target*pow(a,-1,m) % m) for a in targets}:
                raise ValueError('unit-target transport lost complete coverage')
        row['unit_targets_checked'] = len(targets)
        row['nonunit_targets_NOT_claimed'] = True
    for suffix in ('.json', '.txt'):
        shutil.copy2(SHARED_CATALOG.with_suffix(suffix), output.parent/('catalog_before'+suffix))
    if protected != {name: sha(SHARED_CATALOG.with_name(name)) for name in PROTECTED}:
        raise ValueError('protected catalog changed')
    report.update(status='independently_verified_arithmetic_lineage_gains_staged',
        staged_catalog=staged.relative_to(ROOT).as_posix(), staged_JSON_sha256=sha(staged),
        staged_TXT_sha256=sha(staged.with_suffix('.txt')), unchanged_frontier_fingerprint=CURRENT_FP,
        eight_other_catalog_hashes_unchanged=protected, seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('ARITHMETIC_LINEAGE_ADMITTED', [(r['modulus'],r['new_variables'],r['new_metrics']['maxQ']) for r in report['records']], flush=True)


def publish(receipt):
    r = json.loads(receipt.read_bytes()); staged = ROOT/r['staged_catalog']
    if (r['status'] != 'independently_verified_arithmetic_lineage_gains_staged'
            or sha(SHARED_CATALOG) != r['source_catalog_sha256']
            or sha(SHARED_CATALOG.with_suffix('.txt')) != r['source_TXT_sha256']
            or sha(staged) != r['staged_JSON_sha256'] or sha(staged.with_suffix('.txt')) != r['staged_TXT_sha256']):
        raise ValueError('source epoch or staged catalog changed')
    protected = r['eight_other_catalog_hashes_unchanged']
    if protected != {name: sha(SHARED_CATALOG.with_name(name)) for name in PROTECTED}:
        raise ValueError('protected catalog changed')
    payload = json.loads(staged.read_bytes())
    for row in r['records']:
        point = next(p for p in payload['entries'] if p['modulus'] == row['modulus'])
        if inverse_leaf_fingerprint(point) != row['candidate_fingerprint']:
            raise ValueError('staged candidate identity changed')
        require_current_zero_section(point); audit(point)
    for suffix in ('.json','.txt'):
        target = SHARED_CATALOG.with_suffix(suffix); temporary = target.with_suffix(suffix+'.arithmetic-lineage.tmp')
        shutil.copyfile(staged.with_suffix(suffix), temporary); temporary.replace(target)
    atomic_json(receipt.parent/'publication.json', dict(status='independently_verified_arithmetic_lineage_gains_published',
        JSON_sha256=sha(SHARED_CATALOG), TXT_sha256=sha(SHARED_CATALOG.with_suffix('.txt')),
        old_JSON_sha256=r['source_catalog_sha256'], records=r['records'], unchanged_frontier_fingerprint=CURRENT_FP,
        eight_other_catalog_hashes_unchanged=protected, admission_receipt_sha256=sha(receipt)))
    print('PUBLISHED_ARITHMETIC_LINEAGE_GAINS', sha(SHARED_CATALOG), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path); p.add_argument('--output', type=Path)
    p.add_argument('--reviewed', nargs='+'); p.add_argument('--publish-receipt', type=Path)
    p.add_argument('--epoch',choices=('witness_orbit','arithmetic_lineage'),default='witness_orbit')
    a = p.parse_args()
    if a.publish_receipt:
        if a.source or a.output or a.reviewed: p.error('publication accepts only the receipt')
        publish(a.publish_receipt.resolve())
    else:
        if not a.source or not a.output or not a.reviewed: p.error('source, output and reviewed triples required')
        triples = [tuple(map(int,t.split(':'))) for t in a.reviewed]
        if any(len(t) != 3 or min(t) < 1 for t in triples) or len({t[0] for t in triples}) != len(triples):
            p.error('distinct positive modulus:variables:maxQ triples required')
        stage(a.source.resolve(), a.output.resolve(), {m:(v,q) for m,v,q in triples},epoch=a.epoch)

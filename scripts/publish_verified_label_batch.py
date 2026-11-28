"""Publish the two reviewed fixed-width label improvements,without deletions."""
from pathlib import Path
import argparse
import copy
import json
import shutil
import sys
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.promote_round244_1024 import shared_summary
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    verify_shared_leaf_certificate, inverse_leaf_fingerprint, shared_leaf_rank, metrics, residues)

BEFORE = '3eb6a6d32e68259d9b78fe456e6d78712c0d0e68d4fbe021c5db5a7ac5632462'
SOURCES = (
    (16384, 'round2080/labels16384.json', 'f7fbdf343e206ea8f66cf110bec7b9aa87e4c664aac6c6a878c1a70f2d73ae4c',
     'finite_fixed_count_label_portfolio_finished', (35, 6, 160, 130, 364)),
    (32768, 'round2072/joint.json', '9ba8112b9b0a307a44f18e2a0875d50b890476370d9e219ae3262c1ff0f4e134',
     'finite_joint_count_label_choice_finished', (43, 7, 265, 226, 662)))


def check_api(path, modulus, expected, cap):
    point = compile_shared_inverse_leaf(modulus, path=path)
    capped = compile_shared_inverse_leaf(modulus, path=path, coefficient_cap=cap)
    scaled = compile_shared_inverse_leaf(modulus, path=path, target=3)
    if inverse_leaf_fingerprint(point) != expected or inverse_leaf_fingerprint(capped) != expected:
        raise ValueError('default/capped API does not select the reviewed refined point')
    proof = point['verification']
    if proof['unit_pairs'] != modulus//2 or proof['invalid_semantic_gap'] != 1:
        raise ValueError('complete arithmetic/gap replay differs from the reviewed result')
    covered = set()
    for word in proof['all_zero_words']:
        x, y = residues(scaled, [word >> i & 1 for i in range(point['variables'])])
        if x*y % modulus != 3:
            raise ValueError('unit target scaling changed an arithmetic witness')
        covered.add((x, y))
    if covered != {(x, 3*pow(x, -1, modulus) % modulus) for x in range(1, modulus, 2)}:
        raise ValueError('scaled API misses a unit pair')
    return dict(modulus=modulus, variables=point['variables'], metrics=metrics(point),
        fingerprint=expected, coefficient_cap=cap, capped_API_selects_primary=True,
        complete_unit_pairs=len(covered), exact_invalid_gap=1, target3_complete=True)


def publish(output, *, joint_readout_refinement=False):
    output = output.resolve()
    before = ('1856cbdca2cdaaf5b27324844490971a95474e66f4326c5d06958b4ab53467d0'
              if joint_readout_refinement else BEFORE)
    sources = ((32768, 'round2084/majority_labels.json',
        '3043d97b15f8ca76c5de836a653f91424e7e628cf98ee06e6b0db5b5266020ff',
        'finite_label_free_majority_count_synthesis_finished', (43, 7, 265, 226, 658)),) if joint_readout_refinement else SOURCES
    moduli = {row[0] for row in sources}
    if output.exists() or sha(SHARED_CATALOG) != before:
        raise ValueError('fresh receipt and exact reviewed pre-batch catalog required')
    round_name, expected_tests = ('round2084', 734) if joint_readout_refinement else ('round2080', 730)
    controls = ROOT/'research_results/compact_campaign_20261001'/round_name/'full_regression.xml'
    tree = ET.parse(controls).getroot()
    cases = list(tree.iter('testcase'))
    if len(cases) < expected_tests or any(int(s.get(k, 0)) for s in tree.iter('testsuite') for k in ('failures', 'errors', 'skipped')):
        raise ValueError('complete reviewed passing compiler panel required')
    payload = json.loads(SHARED_CATALOG.read_bytes())
    old_other = copy.deepcopy([p for p in payload['entries'] if p['modulus'] not in moduli])
    old_frontier = copy.deepcopy(payload['coefficient_frontier_variants'])
    old_metadata = {k: copy.deepcopy(v) for k, v in payload.items() if k not in ('entries', 'subsequent_verified_promotions')}
    updates, previous = {}, {}
    for modulus, name, expected_sha, status, profile in sources:
        source = ROOT/'research_results/compact_campaign_20261001'/name
        if sha(source) != expected_sha:
            raise ValueError('reviewed batch candidate source changed')
        saved = json.loads(source.read_bytes())
        if saved['status'] != status or saved['candidate'] is None:
            raise ValueError('completed candidate and source status required')
        point = copy.deepcopy(saved['candidate'])
        point['verification'] = verify_shared_leaf_certificate(point)
        point['metrics'] = metrics(point)
        m = point['metrics']
        if ((point['variables'], m['maxQ'], m['nnz'], m['quadratic_terms'], m['L1']) != profile
                or point['modulus'] != modulus or point['target'] != 1 or point['auxiliary_bits']
                or point['verification']['unit_pairs'] != modulus//2 or point['verification']['invalid_semantic_gap'] != 1):
            raise ValueError('reviewed fixed-width batch profile changed')
        old = next(p for p in payload['entries'] if p['modulus'] == modulus)
        if point['variables'] != old['variables'] or not shared_leaf_rank(point) < shared_leaf_rank(old):
            raise ValueError('batch point is not the intended fixed-width lexicographic improvement')
        point.update(source_variables=point['variables'], source_variables_explanation='all physical overlapping-decoder states',
            source_campaign=source.relative_to(ROOT).as_posix(), source_campaign_sha256=sha(source),
            construction_type=('joint_integer_label_and_affine_Boolean_readout_selection' if joint_readout_refinement else
                              'joint_one_hot_additive_count_label_selection' if modulus == 32768 else
                               'fixed_count_label_portfolio_and_complete_zero_word_gauge'),
            source_primitive='globally nonnegative P(S-2z),S in0..3 on the complete verified parent chart',
            solver_used_to_discover_finite_forms=True, reconstruction_uses_no_solver=True,
            global_minimality_proved=False, coefficient_optimality_proved=False,
            uniform_linear_recurrence_proved=False, adapter_range_COPY_and_embedding_costs_excluded=True,
            independent_replay_receipt=output.relative_to(ROOT).as_posix())
        updates[modulus], previous[modulus] = point, copy.deepcopy(old)
    payload['entries'] = [updates.get(p['modulus'], p) for p in payload['entries']]
    for modulus, point in updates.items():
        payload.setdefault('subsequent_verified_promotions', []).append(dict(
            modulus=modulus, variables=point['variables'], previous_metrics=metrics(previous[modulus]),
            metrics=point['metrics'], source=point['source_campaign'], source_sha256=point['source_campaign_sha256'],
            receipt=output.relative_to(ROOT).as_posix(), uniform_linear_compiler_proved=False))
    output.parent.mkdir(parents=True, exist_ok=True)
    staged = output.parent/'staged_label_batch_catalog.json'
    if staged.exists():
        raise ValueError('fresh staging path required')
    atomic_json(staged, payload)
    for modulus, point in updates.items():
        check_api(staged, modulus, inverse_leaf_fingerprint(point), metrics(previous[modulus])['maxQ'])
    protected_names = ('qubo_mod_n_eq_k.json', 'qubo_mod_n_eq_k.txt',
        'qubo_mod_n_eq_k_maxQ2.json', 'qubo_mod_n_eq_k_maxQ2.txt',
        'qubo_mod_n_eq_k_valuation_recipes.json', 'qubo_mod_n_eq_k_valuation_recipes.txt',
        'qubo_mod_n_eq_k_shared_maxQ2.json', 'qubo_mod_n_eq_k_shared_maxQ2.txt')
    protected = {name: sha(SHARED_CATALOG.with_name(name)) for name in protected_names}
    archive = output.parent/'catalog_before_label_batch'
    archive.mkdir(exist_ok=False)
    for path in (SHARED_CATALOG, SHARED_CATALOG.with_suffix('.txt')):
        shutil.copy2(path, archive/path.name)
    if sha(SHARED_CATALOG) != before:
        raise ValueError('concurrent catalog mutation before batch publication')
    atomic_json(SHARED_CATALOG, payload)
    atomic_text(SHARED_CATALOG.with_suffix('.txt'), shared_summary(payload))
    current = json.loads(SHARED_CATALOG.read_bytes())
    if ([p for p in current['entries'] if p['modulus'] not in updates] != old_other
            or current['coefficient_frontier_variants'] != old_frontier
            or {k: v for k, v in current.items() if k not in ('entries', 'subsequent_verified_promotions')} != old_metadata
            or protected != {name: sha(SHARED_CATALOG.with_name(name)) for name in protected_names}):
        raise ValueError('unrelated catalog material changed during batch publication')
    actual = [check_api(SHARED_CATALOG, m, inverse_leaf_fingerprint(p), metrics(previous[m])['maxQ'])
              for m, p in updates.items()]
    atomic_json(output, dict(status=('verified_joint_readout_label_refinement_published' if joint_readout_refinement else
                                    'verified_fixed_width_count_label_batch_published'), updates=actual,
        full_compiler_tests=len(cases), before_shared_sha256=before, new_shared_sha256=sha(SHARED_CATALOG),
        new_shared_TXT_sha256=sha(SHARED_CATALOG.with_suffix('.txt')), protected_catalog_hashes=protected,
        unrelated_entries_metadata_and_all_frontiers_preserved=True,
        uniform_linear_compiler_proved=False))
    print('LABEL_BATCH_PUBLISHED', actual, flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--joint-readout-refinement', action='store_true')
    args = p.parse_args()
    publish(args.output, joint_readout_refinement=args.joint_readout_refinement)

"""Stage and publish the finite43-port32768 inverse leaf; retain44/Q8."""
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
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, verify_shared_leaf_certificate,
    inverse_leaf_fingerprint, shared_leaf_rank, metrics, compile_shared_inverse_leaf, residues)


def api_check(path, expected_fingerprint, expected_low_fingerprint):
    primary = compile_shared_inverse_leaf(32768, path=path)
    low = compile_shared_inverse_leaf(32768, path=path, coefficient_cap=8)
    scaled = compile_shared_inverse_leaf(32768, target=3, path=path)
    if (inverse_leaf_fingerprint(primary) != expected_fingerprint
            or inverse_leaf_fingerprint(low) != expected_low_fingerprint
            or primary['verification']['unit_pairs'] != 16384
            or primary['verification']['invalid_semantic_gap'] != 1):
        raise ValueError('actual default or cap8 API differs from the reviewed proof')
    covered = set()
    for word in primary['verification']['all_zero_words']:
        x, y = residues(scaled, [word >> i & 1 for i in range(primary['variables'])])
        if x*y % 32768 != 3:
            raise ValueError('target3 unit scaling changed a witness')
        covered.add((x, y))
    if covered != {(x, 3*pow(x, -1, 32768) % 32768) for x in range(1, 32768, 2)}:
        raise ValueError('target3 complete unit coverage failed')
    return dict(primary_variables=primary['variables'], primary_metrics=metrics(primary),
        cap8_variables=low['variables'], cap8_metrics=metrics(low), unit_pairs=16384,
        exact_invalid_gap=1, target3_complete=True)


def publish(output, expected_source, label_portfolio=False, joint_choice=False):
    output = output.resolve()
    if label_portfolio and joint_choice:
        raise ValueError('one reviewed publication mode at a time required')
    refinement = label_portfolio or joint_choice
    reviewed_before = ('3eb6a6d32e68259d9b78fe456e6d78712c0d0e68d4fbe021c5db5a7ac5632462' if joint_choice else
                       'b1b8d173478a97531d3d8b8d79e5290e54cd6874f43a3c4c4469fae9140151a4' if label_portfolio else
                       'e5f6e5c91350db9b8ab075b49a93d95d3ce62bfaa2c5a1ce44482c2278865f3d')
    if output.exists() or sha(SHARED_CATALOG) != reviewed_before:
        raise ValueError('fresh receipt and exact reviewed pre-gain catalog required')
    source = ROOT/('research_results/compact_campaign_20261001/round2072/joint.json' if joint_choice else
                   'research_results/compact_campaign_20261001/round2064/labels.json' if label_portfolio else
                   'research_results/compact_campaign_20261001/round2046/portfolio.json')
    if sha(source) != expected_source:
        raise ValueError('reviewed all-seed source changed')
    controls = ROOT/('research_results/compact_campaign_20261001/round2074/full_regression.xml' if joint_choice else
                     'research_results/compact_campaign_20261001/round2064/full_regression.xml' if label_portfolio else
                     'research_results/compact_campaign_20261001/round2046/full_regression.xml')
    tree = ET.parse(controls).getroot()
    cases = list(tree.iter('testcase'))
    if (len(cases) < (725 if joint_choice else 716 if label_portfolio else 705) or any(int(s.get(k, 0)) for s in tree.iter('testsuite')
            for k in ('failures', 'errors', 'skipped'))
            or sum('test_lazy_binary_minor_range' in c.get('classname', '') for c in cases) < 3
            or (joint_choice and sum('test_count_label_choice' in c.get('classname', '') for c in cases) < 3)):
        raise ValueError('complete passing705-test panel with lazy range controls required')
    discovery = json.loads(source.read_bytes())
    expected_status = ('finite_joint_count_label_choice_finished' if joint_choice else
                       'finite_fixed_count_label_portfolio_finished' if label_portfolio else
                       'finite_conditional_range_recovery_finished')
    if (discovery['status'] != expected_status or discovery['candidate'] is None
            or (not refinement and not discovery['strict_catalog_improvement'])):
        raise ValueError('completed exactly verified improving portfolio required')
    point = copy.deepcopy(discovery['candidate'])
    point['verification'] = verify_shared_leaf_certificate(point)
    point['metrics'] = metrics(point)
    if ((point['modulus'], point['variables'], point['auxiliary_bits']) != (32768, 43, 0)
            or point['metrics']['maxQ'] > (7 if refinement else 12) or point['verification']['unit_pairs'] != 16384
            or point['verification']['invalid_semantic_gap'] != 1):
        raise ValueError('reviewed43-port complete unit/gap profile changed')
    before = sha(SHARED_CATALOG)
    payload = json.loads(SHARED_CATALOG.read_bytes())
    old = next(p for p in payload['entries'] if p['modulus'] == 32768)
    if (old['variables'], metrics(old)['maxQ']) != ((43, 7) if joint_choice else (43, 11) if label_portfolio else (44, 8)) or not shared_leaf_rank(point) < shared_leaf_rank(old):
        raise ValueError('reviewed44/Q8 baseline or variable-first gain changed')
    point.update(source_variables=43, source_variables_explanation='all physical overlapping-decoder leaf states',
        source_campaign=source.relative_to(ROOT).as_posix(), source_campaign_sha256=sha(source),
        construction_type=('joint_one_hot_verified_count_label_cost_selection' if joint_choice else
                           'fixed_odd_mask_count_label_portfolio_and_complete_zero_word_gauge' if label_portfolio else
                           'conditional_two_count_GF2_geometry_and_lazy_binary_minor_range_SAT'),
        source_primitive='P(S-2z),integer-affine S in0..3 on complete verified parent care',
        solver_used_to_discover_finite_forms=True, reconstruction_uses_no_solver=True,
        global_minimality_proved=False, coefficient_optimality_proved=False,
        uniform_linear_recurrence_proved=False, adapter_range_COPY_and_embedding_costs_excluded=True,
        independent_replay_receipt=output.relative_to(ROOT).as_posix())
    previous_other = [p for p in payload['entries'] if p['modulus'] != 32768]
    previous_frontiers = copy.deepcopy(payload.get('coefficient_frontier_variants', []))
    previous_metadata = {k: copy.deepcopy(v) for k, v in payload.items()
        if k not in ('entries', 'coefficient_frontier_variants', 'subsequent_verified_promotions')}
    payload['entries'] = [point if p['modulus'] == 32768 else p for p in payload['entries']]
    frontier = payload.setdefault('coefficient_frontier_variants', [])
    if not refinement and not any(inverse_leaf_fingerprint(p) == inverse_leaf_fingerprint(old) for p in frontier):
        frontier.append(copy.deepcopy(old))
    payload.setdefault('subsequent_verified_promotions', []).append(dict(modulus=32768,
        previous_variables=old['variables'], previous_maxQ=metrics(old)['maxQ'], variables=43, maxQ=point['metrics']['maxQ'],
        old44_Q8_preserved=True, source=point['source_campaign'], source_sha256=sha(source),
        receipt=output.relative_to(ROOT).as_posix(), uniform_linear_recurrence_proved=False))
    output.parent.mkdir(parents=True, exist_ok=True)
    staged = output.parent/'staged_conditional_count_catalog.json'
    if staged.exists():
        raise ValueError('fresh staging file required')
    atomic_json(staged, payload)
    expected = inverse_leaf_fingerprint(point)
    low = inverse_leaf_fingerprint(point if point['metrics']['maxQ'] <= 8 else
                                   compile_shared_inverse_leaf(32768, coefficient_cap=8))
    checked = api_check(staged, expected, low)
    protected_names = ('qubo_mod_n_eq_k.json', 'qubo_mod_n_eq_k.txt',
        'qubo_mod_n_eq_k_maxQ2.json', 'qubo_mod_n_eq_k_maxQ2.txt',
        'qubo_mod_n_eq_k_valuation_recipes.json', 'qubo_mod_n_eq_k_valuation_recipes.txt',
        'qubo_mod_n_eq_k_shared_maxQ2.json', 'qubo_mod_n_eq_k_shared_maxQ2.txt')
    protected = {name: sha(SHARED_CATALOG.with_name(name)) for name in protected_names}
    archive = output.parent/'catalog_before_conditional_count_gain'
    archive.mkdir(exist_ok=False)
    for path in (SHARED_CATALOG, SHARED_CATALOG.with_suffix('.txt')):
        shutil.copy2(path, archive/path.name)
    if sha(SHARED_CATALOG) != before:
        raise ValueError('concurrent catalog mutation before publication')
    atomic_json(SHARED_CATALOG, payload)
    atomic_text(SHARED_CATALOG.with_suffix('.txt'), shared_summary(payload))
    current = json.loads(SHARED_CATALOG.read_bytes())
    if ([p for p in current['entries'] if p['modulus'] != 32768] != previous_other
            or current['coefficient_frontier_variants'][:len(previous_frontiers)] != previous_frontiers
            or {k: v for k, v in current.items() if k not in
                ('entries', 'coefficient_frontier_variants', 'subsequent_verified_promotions')} != previous_metadata
            or protected != {name: sha(SHARED_CATALOG.with_name(name)) for name in protected_names}):
        raise ValueError('unrelated protected material changed')
    actual = api_check(SHARED_CATALOG, expected, low)
    atomic_json(output, dict(status='verified43_port32768_inverse_leaf_published', **actual,
        previous_variables=old['variables'], previous_maxQ=metrics(old)['maxQ'], hidden_auxiliaries=0,
        candidate_fingerprint=expected, cap8_fingerprint=low, old44_Q8_preserved=True,
        full_compiler_tests=len(cases), source_sha256=sha(source),
        old_shared_sha256=before, new_shared_sha256=sha(SHARED_CATALOG),
        new_shared_TXT_sha256=sha(SHARED_CATALOG.with_suffix('.txt')),
        protected_catalog_hashes=protected, unrelated_primary_entries_and_frontiers_preserved=True,
        uniform_linear_compiler_proved=False))
    print('PUBLISHED_CONDITIONAL_COUNT_GAIN', checked, flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--source-sha256', required=True)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--label-portfolio', action='store_true')
    mode.add_argument('--joint-choice', action='store_true')
    args = p.parse_args()
    publish(args.output, args.source_sha256, args.label_portfolio, args.joint_choice)

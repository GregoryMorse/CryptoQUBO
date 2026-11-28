"""Publish the verified35-port inverse leaf, retaining the36/Q6 frontier."""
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


def run(output, portfolio=False):
    output = output.resolve()
    if output.exists():
        raise ValueError('fresh immutable general-count publication receipt required')
    controls = ROOT/('research_results/compact_campaign_20261001/round2022/full_regression.xml' if portfolio else
                     'research_results/compact_campaign_20261001/round2018/full_regression.xml')
    tree = ET.parse(controls).getroot()
    cases = list(tree.iter('testcase'))
    if (len(cases) < (694 if portfolio else 692) or any(int(s.get(k, 0)) for s in tree.iter('testsuite') for k in ('failures', 'errors', 'skipped'))
            or sum('test_general_count_dyadic_lift' in c.get('classname', '') for c in cases) < 10
            or sum('test_binary_minor_count_range' in c.get('classname', '') for c in cases) < 4):
        raise ValueError('complete passing692-test panel with general-count and binary-minor controls required')
    before = ('497fba781f75217c0b1281e31ec13b3b5ffc0555780a1cf01ef46330bed9bfb5' if portfolio else
              '197907a8f71708d65b49a92f5d44e6ac46a58a2101911fdf7f423794ec10bc79')
    if sha(SHARED_CATALOG) != before:
        raise ValueError('reviewed pre-gain catalog changed')
    source = ROOT/('research_results/compact_campaign_20261001/round2026/portfolio.json' if portfolio else
                  'research_results/compact_campaign_20261001/round2018/compiled.json')
    expected_source = ('e80006fe00e6a1bd78f036511ababbcf02a65a7f1f988fee4e484e70d1f67c8c' if portfolio else
                       '53241965a2ef9fd7105ed6d355494773f73ae46cdd46226c561602a487964dbb')
    if sha(source) != expected_source:
        raise ValueError('reviewed positive count source changed')
    discovery = json.loads(source.read_bytes())
    expected_status = ('verified35_port_count_portfolio_improvement' if portfolio else
                       'exact35_port_general_integer_count_lift_verified')
    if discovery['status'] != expected_status:
        raise ValueError('completed exact general-count composition required')
    point = copy.deepcopy(discovery['candidate'])
    point['verification'] = verify_shared_leaf_certificate(point)
    point['metrics'] = metrics(point)
    m = point['metrics']
    if ((point['modulus'], point['variables'], point['auxiliary_bits'], m['maxQ'], m['nnz'], m['quadratic_terms'], m['L1'])
            != ((16384, 35, 0, 6, 169, 138, 400) if portfolio else (16384, 35, 0, 9, 196, 165, 546))
            or point['verification']['unit_pairs'] != 8192 or point['verification']['invalid_semantic_gap'] != 1
            or m['maxh'] != 0 or m['maxJ'] != (1.5 if portfolio else 2.25)):
        raise ValueError('reviewed35-port material/profile changed')
    payload = json.loads(SHARED_CATALOG.read_bytes())
    old = next(p for p in payload['entries'] if p['modulus'] == 16384)
    if ((old['variables'], metrics(old)['maxQ']) != ((35, 9) if portfolio else (36, 6))
            or not shared_leaf_rank(point) < shared_leaf_rank(old)):
        raise ValueError('new point does not improve the reviewed variable-first baseline')
    point.update(source_variables=35, source_variables_explanation='all physical overlapping-decoder leaf states',
        source_campaign=source.relative_to(ROOT).as_posix(), source_campaign_sha256=sha(source),
        construction_type=('same_width_general_count_portfolio_lexicographic_refinement' if portfolio else
                           'joint_count_clique_geometry_and_binary_minor_LP_then_exact_general_count_composition'),
        source_primitive='P(S-2z),integer-affine S in0..3 on the complete verified parent zero set',
        solver_used_to_discover_finite_forms=True, reconstruction_uses_no_solver=True,
        global_minimality_proved=False, coefficient_optimality_proved=False,
        uniform_linear_recurrence_proved=False, adapter_range_COPY_and_embedding_costs_excluded=True,
        independent_replay_receipt=output.relative_to(ROOT).as_posix())
    previous_other_entries = [p for p in payload['entries'] if p['modulus'] != 16384]
    previous_frontiers = copy.deepcopy(payload.get('coefficient_frontier_variants', []))
    metadata = {k: copy.deepcopy(v) for k, v in payload.items()
                if k not in ('entries', 'coefficient_frontier_variants', 'subsequent_verified_promotions')}
    payload['entries'] = [point if p['modulus'] == 16384 else p for p in payload['entries']]
    frontiers = payload.setdefault('coefficient_frontier_variants', [])
    if not portfolio and not any(inverse_leaf_fingerprint(p) == inverse_leaf_fingerprint(old) for p in frontiers):
        frontiers.append(copy.deepcopy(old))
    payload.setdefault('subsequent_verified_promotions', []).append(dict(
        modulus=16384, previous_variables=old['variables'], previous_maxQ=metrics(old)['maxQ'], variables=35, maxQ=m['maxQ'],
        previous36_variable_Q6_preserved_as_coefficient_frontier=True,
        source=point['source_campaign'], source_sha256=sha(source),
        receipt=output.relative_to(ROOT).as_posix(), uniform_linear_recurrence_proved=False))
    output.parent.mkdir(parents=True, exist_ok=True)
    staged = output.parent/'staged_general_count_catalog.json'
    if staged.exists():
        raise ValueError('fresh staging catalog required')
    atomic_json(staged, payload)
    loaded = compile_shared_inverse_leaf(16384, path=staged)
    if inverse_leaf_fingerprint(loaded) != inverse_leaf_fingerprint(point):
        raise ValueError('staged default API did not select35 variables')
    low = compile_shared_inverse_leaf(16384, path=staged, coefficient_cap=6)
    expected_low = point if portfolio else old
    if inverse_leaf_fingerprint(low) != inverse_leaf_fingerprint(expected_low):
        raise ValueError('staged cap6 API changed the reviewed selection')
    scaled = compile_shared_inverse_leaf(16384, target=3, path=staged)
    covered = set()
    for word in loaded['verification']['all_zero_words']:
        x, y = residues(scaled, [word >> i & 1 for i in range(35)])
        if x*y % 16384 != 3:
            raise ValueError('staged target3 API changed a unit witness')
        covered.add((x, y))
    if covered != {(x, 3*pow(x, -1, 16384) % 16384) for x in range(1, 16384, 2)}:
        raise ValueError('staged target3 API misses a unit pair')
    rendered = shared_summary(payload)
    protected_names = ('qubo_mod_n_eq_k.json', 'qubo_mod_n_eq_k.txt',
        'qubo_mod_n_eq_k_maxQ2.json', 'qubo_mod_n_eq_k_maxQ2.txt',
        'qubo_mod_n_eq_k_valuation_recipes.json', 'qubo_mod_n_eq_k_valuation_recipes.txt',
        'qubo_mod_n_eq_k_shared_maxQ2.json', 'qubo_mod_n_eq_k_shared_maxQ2.txt')
    protected = {name: sha(SHARED_CATALOG.with_name(name)) for name in protected_names}
    backup = output.parent/('catalog_before_count_portfolio' if portfolio else 'catalog_before_general_count')
    backup.mkdir(exist_ok=False)
    for path in (SHARED_CATALOG, SHARED_CATALOG.with_suffix('.txt')):
        shutil.copy2(path, backup/path.name)
    if sha(SHARED_CATALOG) != before:
        raise ValueError('concurrent catalog mutation before publication')
    atomic_json(SHARED_CATALOG, payload)
    atomic_text(SHARED_CATALOG.with_suffix('.txt'), rendered)
    current = json.loads(SHARED_CATALOG.read_bytes())
    if ([p for p in current['entries'] if p['modulus'] != 16384] != previous_other_entries
            or current['coefficient_frontier_variants'][:len(previous_frontiers)] != previous_frontiers
            or {k: v for k, v in current.items() if k not in ('entries', 'coefficient_frontier_variants', 'subsequent_verified_promotions')} != metadata
            or protected != {name: sha(SHARED_CATALOG.with_name(name)) for name in protected_names}):
        raise ValueError('unrelated catalog material changed')
    if inverse_leaf_fingerprint(compile_shared_inverse_leaf(16384)) != inverse_leaf_fingerprint(point):
        raise ValueError('published default API changed')
    if inverse_leaf_fingerprint(compile_shared_inverse_leaf(16384, coefficient_cap=6)) != inverse_leaf_fingerprint(expected_low):
        raise ValueError('published coefficient-cap API changed')
    atomic_json(output, dict(status='verified35_variable_general_count_leaf_published',
        modulus=16384, previous_variables=old['variables'], previous_primary_maxQ=metrics(old)['maxQ'], variables=35, hidden_auxiliaries=0, metrics=m,
        complete_parent_rows=4096, unit_pairs=8192, exact_invalid_gap=1,
        old36_variable_maxQ6_preserved=True, cap6_API_variables=expected_low['variables'], canonical_and_target3_API_replayed=True,
        full_compiler_tests=len(cases), old_shared_sha256=before, new_shared_sha256=sha(SHARED_CATALOG),
        new_shared_TXT_sha256=sha(SHARED_CATALOG.with_suffix('.txt')),
        candidate_fingerprint=inverse_leaf_fingerprint(point), protected_catalog_hashes=protected,
        unrelated_primary_entries_and_frontiers_preserved=True,
        full_native35_variable_cube_enumerated=False, uniform_linear_compiler_proved=False))
    print('PUBLISHED_GENERAL_COUNT_GAIN', 16384, 35, m, flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--portfolio', action='store_true')
    a = p.parse_args()
    run(a.output, a.portfolio)

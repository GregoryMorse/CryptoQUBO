"""Reviewed 8192 publication with source-bound typed global certificates.

This finite transaction does not relax the standalone native-cube guard,
replace disjoint radix entries, or claim a uniform inverse compiler.
"""
from pathlib import Path
import argparse
import copy
import json
import shutil
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, SHARED_MAXQ2_CATALOG,
    inverse_leaf_fingerprint, metrics, complement_shared_leaf,
    verify_shared_leaf_certificate, compile_shared_inverse_leaf)
from sat_qubo.modular_cache import load_modular_cache
from scripts.orient_affine_count_frontier import replay
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.promote_round244_1024 import shared_summary
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(review_path, output):
    review_path = review_path.resolve()
    output = output.resolve()
    if output.exists():
        raise ValueError('fresh immutable typed publication receipt required')
    review = json.loads(review_path.read_bytes())
    if sha(SHARED_CATALOG) != review['shared_sha256'] or sha(SHARED_MAXQ2_CATALOG) != review['maxQ2_sha256']:
        raise ValueError('reviewed catalog source changed')
    base = ROOT / 'research_results/compact_campaign_20261001'
    baseline_path = base / 'round1896/baseline8192.json'
    oriented_path = base / 'round1894/oriented8192.json'
    independent_path = base / 'round1898/independent8192.json'
    baseline = json.loads(baseline_path.read_bytes())
    oriented = json.loads(oriented_path.read_bytes())
    independent = json.loads(independent_path.read_bytes())
    if baseline['status'] != 'finite_current8192_native_quotient_independently_verified' or independent['status'] != 'finite_affine_count_and_independent_core_verified':
        raise ValueError('complete independent positive sources required')
    if json.loads(json.dumps(load_modular_cache()[8192, 1, False])) != baseline['source_legacy_entry']:
        raise ValueError('legacy quotient source changed')
    primary = copy.deepcopy(baseline['records'][0]['candidate'])
    expected = complement_shared_leaf(baseline['source_parent'], baseline['gauge_score'][-1])
    if inverse_leaf_fingerprint(expected) != inverse_leaf_fingerprint(primary):
        raise ValueError('source-bound quotient gauge reconstruction failed')
    orientation_replay = replay(oriented)
    variant = copy.deepcopy(independent['records'][0]['candidate'])
    candidates = [r['candidate'] for r in oriented['records'] if r.get('candidate')]
    if inverse_leaf_fingerprint(variant) not in {inverse_leaf_fingerprint(p) for p in candidates}:
        raise ValueError('independent core audit is not the source-bound gauged program')
    for point, wanted in ((primary, (28, 18, 278, 254)), (variant, (30, 3, 94, 73))):
        q = metrics(point)
        if (point['modulus'], point['target'], point['auxiliary_bits']) != (8192, 1, 0) or (point['variables'], q['maxQ'], q['nnz'], q['quadratic_terms']) != wanted:
            raise ValueError('reviewed finite result changed')
        point.update(verification=verify_shared_leaf_certificate(point), metrics=q,
            uniform_linear_recurrence_proved=False, global_minimality_proved=False,
            independent_replay_receipt=output.relative_to(ROOT).as_posix())
    variant.update(coefficient_frontier_variant=True, selected_by_explicit_coefficient_cap_only=True)
    primary.update(source_campaign=baseline_path.relative_to(ROOT).as_posix(), source_campaign_sha256=sha(baseline_path))
    variant.update(source_campaign=oriented_path.relative_to(ROOT).as_posix(), source_campaign_sha256=sha(oriented_path),
        independent_core_audit_source=independent_path.relative_to(ROOT).as_posix())
    payload = json.loads(SHARED_CATALOG.read_bytes())
    if any(p['modulus'] == 8192 for p in payload['entries'] + payload.get('coefficient_frontier_variants', [])):
        raise ValueError('8192 already published; a new review is needed')
    protected_names = ('qubo_mod_n_eq_k.json', 'qubo_mod_n_eq_k.txt',
        'qubo_mod_n_eq_k_maxQ2.json', 'qubo_mod_n_eq_k_maxQ2.txt',
        'qubo_mod_n_eq_k_valuation_recipes.json', 'qubo_mod_n_eq_k_valuation_recipes.txt',
        SHARED_MAXQ2_CATALOG.name, SHARED_MAXQ2_CATALOG.with_suffix('.txt').name)
    protected = {name: sha(SHARED_CATALOG.with_name(name)) for name in protected_names}
    payload['entries'] = sorted([*payload['entries'], primary], key=lambda p: p['modulus'])
    payload.setdefault('coefficient_frontier_variants', []).append(variant)
    payload['coefficient_frontier_variants'].sort(key=lambda p: (p['modulus'], p['variables']))
    payload.setdefault('subsequent_verified_promotions', []).append(dict(
        construction='source_bound_integer_affine_count_DAG_and_independent_native_core',
        new_shared_moduli=[8192], new_arithmetic_moduli=[], maxQ2_changed=[],
        receipt=output.relative_to(ROOT).as_posix(), uniform_linear_recurrence_proved=False))
    rendered = shared_summary(payload)
    backup = output.parent / 'catalog_before_typed8192'
    backup.mkdir(parents=True, exist_ok=False)
    for path in (SHARED_CATALOG, SHARED_CATALOG.with_suffix('.txt')):
        shutil.copy2(path, backup / path.name)
    if sha(SHARED_CATALOG) != review['shared_sha256'] or sha(SHARED_MAXQ2_CATALOG) != review['maxQ2_sha256']:
        raise ValueError('concurrent catalog mutation')
    atomic_json(SHARED_CATALOG, payload)
    atomic_text(SHARED_CATALOG.with_suffix('.txt'), rendered)
    checks = []
    for cap, width, q in ((None, 28, 18), (3, 30, 3), (8, 30, 3), (18, 28, 18)):
        point = compile_shared_inverse_leaf(8192, coefficient_cap=cap)
        if (point['variables'], metrics(point)['maxQ'], point['verification']['status']) != (width, q, 'verified'):
            raise ValueError('published API selection or proof changed')
        checks.append(dict(cap=cap, variables=width, maxQ=q))
    if protected != {name: sha(SHARED_CATALOG.with_name(name)) for name in protected_names}:
        raise ValueError('protected catalogs changed')
    atomic_json(output, dict(status='reviewed_typed8192_frontier_published',
        primary=dict(variables=28, **metrics(primary)), coefficient_variant=dict(variables=30, **metrics(variant)),
        source_bound_orientation=orientation_replay, API_checks=checks,
        old_shared_sha256=review['shared_sha256'], new_shared_sha256=sha(SHARED_CATALOG),
        new_shared_txt_sha256=sha(SHARED_CATALOG.with_suffix('.txt')),
        protected_catalog_hashes_unchanged=protected, uniform_linear_recurrence_proved=False,
        adapter_range_COPY_and_embedding_costs_excluded=True))
    print('PUBLISHED_8192', checks, flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--review', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--controls', type=Path, required=True)
    a = p.parse_args()
    import xml.etree.ElementTree as ET
    suites = list(ET.parse(a.controls).getroot().iter('testsuite'))
    if not suites or any(int(s.get('failures', 0)) or int(s.get('errors', 0)) for s in suites):
        raise ValueError('passing current typed-certificate controls required')
    run(a.review, a.output)

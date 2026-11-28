"""Reviewed 29/Q4 frontier transaction with independent source reconstruction."""
from pathlib import Path
import argparse
import copy
import json
import shutil
import sys
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.promised_terminal_relation import audit
from scripts.orient_promised_relation_frontier import replay
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, SHARED_MAXQ2_CATALOG,
    inverse_leaf_fingerprint, shared_leaf_rank, metrics, compile_shared_inverse_leaf,
    verify_shared_leaf_certificate)
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.promote_round244_1024 import shared_summary
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(review_path, output):
    output = output.resolve(); review_path = review_path.resolve()
    if output.exists():
        raise ValueError('fresh immutable relation frontier publication required')
    review = json.loads(review_path.read_bytes())
    if sha(SHARED_CATALOG) != review['shared_sha256'] or sha(SHARED_MAXQ2_CATALOG) != review['maxQ2_sha256']:
        raise ValueError('reviewed source catalog changed')
    base = ROOT / 'research_results/compact_campaign_20261001'
    raw_path = base / 'round1908/promised8192.json'
    gauge_path = base / 'round1910/oriented8192.json'
    raw = json.loads(raw_path.read_bytes()); gauged = json.loads(gauge_path.read_bytes())
    if raw['status'] != 'finite_promised_terminal_cells_verified' or gauged['status'] != 'finite_promised_relation_gauge_verified':
        raise ValueError('complete verified relation sources required')
    original = raw['verified_candidate_parent_portfolio'][0]
    raw_parents = {inverse_leaf_fingerprint(r['candidate']): r['candidate'] for r in raw['records']}
    for point in gauged['verified_candidate_parent_portfolio']:
        if inverse_leaf_fingerprint(point) not in raw_parents:
            raise ValueError('relation-gauge source is not a verified raw synthesis point')
        audit(original, point)
    source_replay = replay(gauged)
    point = copy.deepcopy(min((r['candidate'] for r in gauged['records']), key=shared_leaf_rank))
    met = metrics(point)
    if (point['modulus'], point['variables'], point['auxiliary_bits'], met['maxQ'], met['nnz'], met['quadratic_terms'], met['L1']) != (8192, 29, 0, 4, 106, 81, 213):
        raise ValueError('explicitly reviewed29/Q4 result changed')
    point.update(verification=verify_shared_leaf_certificate(point), metrics=met,
        source_campaign=gauge_path.relative_to(ROOT).as_posix(), source_campaign_sha256=sha(gauge_path),
        source_relation_campaign=raw_path.relative_to(ROOT).as_posix(), source_relation_campaign_sha256=sha(raw_path),
        independent_replay_receipt=output.relative_to(ROOT).as_posix(),
        coefficient_frontier_variant=True, selected_by_explicit_coefficient_cap_only=True,
        global_minimality_proved=False, uniform_linear_recurrence_proved=False,
        conditional_36_pattern_primitive_NOT_a_total_six_input_gate=True)
    payload = json.loads(SHARED_CATALOG.read_bytes())
    old_primary = copy.deepcopy(payload['entries'])
    before_variants = copy.deepcopy(payload.get('coefficient_frontier_variants', []))
    pool = [e for e in [*payload['entries'], *before_variants, point] if e['modulus'] == 8192]
    primary = next(e for e in payload['entries'] if e['modulus'] == 8192)
    if inverse_leaf_fingerprint(min(pool, key=shared_leaf_rank)) != inverse_leaf_fingerprint(primary):
        raise ValueError('this review must not change the primary variable-first point')
    selected = {}
    for cap in sorted({metrics(p)['maxQ'] for p in pool}):
        winner = min((p for p in pool if metrics(p)['maxQ'] <= cap), key=shared_leaf_rank)
        identity = inverse_leaf_fingerprint(winner)
        if identity != inverse_leaf_fingerprint(primary):
            selected[identity] = winner
    if sorted((p['variables'], metrics(p)['maxQ']) for p in selected.values()) != [(29, 4), (30, 3)]:
        raise ValueError('unreviewed coefficient frontier change')
    protected_names = ('qubo_mod_n_eq_k.json', 'qubo_mod_n_eq_k.txt',
        'qubo_mod_n_eq_k_maxQ2.json', 'qubo_mod_n_eq_k_maxQ2.txt',
        'qubo_mod_n_eq_k_valuation_recipes.json', 'qubo_mod_n_eq_k_valuation_recipes.txt',
        SHARED_MAXQ2_CATALOG.name, SHARED_MAXQ2_CATALOG.with_suffix('.txt').name)
    protected = {n: sha(SHARED_CATALOG.with_name(n)) for n in protected_names}
    payload['coefficient_frontier_variants'] = sorted(
        [*(p for p in before_variants if p['modulus'] != 8192), *selected.values()],
        key=lambda p: (p['modulus'], shared_leaf_rank(p)))
    payload.setdefault('subsequent_verified_promotions', []).append(dict(
        construction='promised_terminal_relation_cell_with_affine_output_gauge',
        changed_coefficient_frontiers=[8192], primary_changed=[], maxQ2_changed=[],
        receipt=output.relative_to(ROOT).as_posix(), uniform_linear_recurrence_proved=False))
    rendered = shared_summary(payload)
    if payload['entries'] != old_primary:
        raise ValueError('primary entries changed during preflight')
    backup = output.parent / 'catalog_before_promised_relation_frontier'
    backup.mkdir(parents=True, exist_ok=False)
    for path in (SHARED_CATALOG, SHARED_CATALOG.with_suffix('.txt')):
        shutil.copy2(path, backup / path.name)
    if sha(SHARED_CATALOG) != review['shared_sha256']:
        raise ValueError('concurrent shared catalog mutation')
    atomic_json(SHARED_CATALOG, payload); atomic_text(SHARED_CATALOG.with_suffix('.txt'), rendered)
    checks = []
    for cap, width, bound in ((None, 28, 18), (3, 30, 3), (4, 29, 4), (8, 29, 4), (18, 28, 18)):
        p = compile_shared_inverse_leaf(8192, coefficient_cap=cap)
        if (p['variables'], metrics(p)['maxQ'], p['verification']['status']) != (width, bound, 'verified'):
            raise ValueError('published API coefficient profile differs from review')
        checks.append(dict(cap=cap, variables=width, maxQ=bound))
    if protected != {n: sha(SHARED_CATALOG.with_name(n)) for n in protected_names}:
        raise ValueError('protected catalogs mutated')
    atomic_json(output, dict(status='reviewed_promised_relation_frontier_published',
        new_point=dict(variables=29, **met), source_bound_replay=source_replay,
        independent_unit_pairs=point['verification']['unit_pairs'], API_checks=checks,
        old_shared_sha256=review['shared_sha256'], new_shared_sha256=sha(SHARED_CATALOG),
        new_shared_txt_sha256=sha(SHARED_CATALOG.with_suffix('.txt')),
        all_primary_entries_unchanged=True, protected_catalog_hashes_unchanged=protected,
        uniform_linear_recurrence_proved=False, factor_range_and_adapter_costs_excluded=True))
    print('PUBLISHED_PROMISED_RELATION', checks, flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--review', type=Path, required=True); p.add_argument('--output', type=Path, required=True)
    p.add_argument('--controls', type=Path, required=True); a = p.parse_args()
    import xml.etree.ElementTree as ET
    suites = list(ET.parse(a.controls).getroot().iter('testsuite'))
    if not suites or any(int(s.get('errors', 0)) or int(s.get('failures', 0)) for s in suites):
        raise ValueError('passing source relation and symmetry controls required')
    run(a.review, a.output)

"""Publish independently replayed variable-first and coefficient-cap frontiers.

The disjoint main/strict catalogs are read-only. Preserve existing better
points and binary-controller variants. Migrate valuation recipes to exact
parent-certificate fingerprints before changing unrelated shared entries.
"""
from pathlib import Path
import argparse
import copy
import hashlib
import json
import shutil
import sys
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, SHARED_MAXQ2_CATALOG, inverse_leaf_fingerprint, metrics, verify_shared_leaf)
from sat_qubo.dyadic_valuation_leaf import VALUATION_CATALOG
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from scripts.audit_partial_alias_candidate import audit
from scripts.generate_dyadic_valuation_catalog import compile_recipe, summary as recipe_summary
from sat_qubo.dyadic_valuation_leaf import verify_valuation_components, metrics as valuation_metrics
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_round244_1024 import write_shared_summary


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(leaf):
    m = metrics(leaf)
    return (leaf['variables'], leaf['auxiliary_bits'], m['maxQ'],
            int(sorted(leaf['left_weights']) != sorted(leaf['right_weights'])), m['nnz'], m['L1'])


def run(snapshot, output):
    if output.exists() or SHARED_MAXQ2_CATALOG.exists():
        raise ValueError('fresh shared frontier publication required')
    base = snapshot / 'research_results/compact_campaign_20261001'
    strict = ROOT / 'sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json'
    if sha(strict) != sha(base / 'round1413_strict_source.json'):
        raise ValueError('strict source catalog changed')
    read_only = [DEFAULT_MODULAR_CACHE, DEFAULT_MODULAR_CACHE.with_suffix('.txt'), strict]
    protected = {p.name: sha(p) for p in read_only}
    before_shared = sha(SHARED_CATALOG); shared = json.loads(SHARED_CATALOG.read_bytes())
    recipes = json.loads(VALUATION_CATALOG.read_bytes())
    old_entries = {e['modulus']: copy.deepcopy(e) for e in shared['entries']}
    cache = load_modular_cache(strict); loaded = {}; proofs = []
    for p, source_round, audit_round in ((27, 1414, 1415), (81, 1414, 1415), (2048, 1413, 1414)):
        source = base / f'round{source_round}/shared{p}.json'
        saved_proof = base / f'round{audit_round}/audit{p}.json'
        d = json.loads(source.read_bytes()); previous = json.loads(saved_proof.read_bytes())
        if (d['source_catalog_sha256'] != sha(strict)
                or previous['candidate_report_sha256'] != sha(source)):
            raise ValueError('candidate or independent proof provenance differs')
        for field in ('candidate', 'variable_first_candidate'):
            if field not in d:
                continue
            fresh = audit(d[field], cache[p, 1, False])
            if json.loads(json.dumps(fresh)) != previous['records'][field]:
                raise ValueError('fresh local scalar audit differs from server')
            proofs.append(dict(modulus=p, field=field, independent_audit=fresh))
        loaded[p] = d
    choices = dict(old_entries); changes = []
    for p in (27, 81):
        leaf = loaded[p]['variable_first_candidate']
        if p not in choices or rank(leaf) < rank(choices[p]):
            leaf = copy.deepcopy(leaf)
            leaf['verification'] = verify_shared_leaf(leaf); leaf['metrics'] = metrics(leaf)
            choices[p] = leaf
            changes.append(dict(modulus=p, old_rank=rank(old_entries[p]) if p in old_entries else None,
                                new_rank=rank(leaf)))
    if {r['modulus'] for r in changes} != {27, 81}:
        raise ValueError('reviewed two variable-first updates no longer apply')
    shared['entries'] = [choices[p] for p in sorted(choices)]
    shared.setdefault('subsequent_verified_promotions', []).extend(
        dict(modulus=r['modulus'], construction='exact_partial_alias_and_affine_gauge',
             old_rank=r['old_rank'], new_rank=r['new_rank'], strict_disjoint_catalog_mutated=False)
        for r in changes)
    cap_points = {}
    for leaf in [*shared['entries'], *(loaded[p]['candidate'] for p in (27, 81, 2048))]:
        if leaf['auxiliary_bits'] or metrics(leaf)['maxQ'] > 2:
            continue
        p = leaf['modulus']
        if p not in cap_points or rank(leaf) < rank(cap_points[p]):
            cap_points[p] = copy.deepcopy(leaf)
    for leaf in cap_points.values():
        leaf['verification'] = verify_shared_leaf(leaf); leaf['metrics'] = metrics(leaf)
    cap_catalog = dict(format=shared['format'], entries=[cap_points[p] for p in sorted(cap_points)],
        description='Verified raw-maxQ2 shared affine decoder frontier; NOT the disjoint radix cache.',
        finite_catalog_only=True, uniform_linear_recurrence_proved=False, global_minimality_proved=False,
        maximum_absolute_coefficient=2, auxiliary_bits=0, binary_modulo_adapter_cost_included=False,
        source_strict_disjoint_catalog_sha256=sha(strict))
    # Bind each recipe to its unchanged exact parent, not every unrelated row
    # or metadata field in a whole catalog. Retain the historical file hash.
    migrated = []
    for recipe in recipes['entries']:
        if recipe['parent_kind'] != 'shared_unit_catalog':
            continue
        p = 1 << recipe['residual_width']
        if inverse_leaf_fingerprint(old_entries[p]) != inverse_leaf_fingerprint(choices[p]):
            raise ValueError('recipe unit parent actually changed; fresh recipe synthesis required')
        recipe['parent_leaf_sha256'] = inverse_leaf_fingerprint(choices[p]); migrated.append(p)
    for recipe in recipes['entries']:
        leaf = compile_recipe(recipe, SHARED_CATALOG)
        if valuation_metrics(leaf) != recipe['metrics'] or verify_valuation_components(leaf) != recipe['component_proof']:
            raise ValueError('recipe component proof changed during migration')
    backup = output.parent / 'catalog_before_alias_frontier'; backup.mkdir(parents=True, exist_ok=True)
    for path in (SHARED_CATALOG, SHARED_CATALOG.with_suffix('.txt'), VALUATION_CATALOG, VALUATION_CATALOG.with_suffix('.txt')):
        target = backup / path.name
        if target.exists():
            raise ValueError('immutable pre-publication backup already exists')
        shutil.copy2(path, target)
    # Install compatible recipe identities BEFORE the shared catalog update.
    atomic_json(VALUATION_CATALOG, recipes)
    VALUATION_CATALOG.with_suffix('.txt').write_text(recipe_summary(recipes), encoding='utf-8')
    atomic_json(SHARED_CATALOG, shared); write_shared_summary(shared)
    atomic_json(SHARED_MAXQ2_CATALOG, cap_catalog)
    lines = ['# Verified shared-decoder maxQ2 profile. NOT disjoint radices; adapter costs excluded.']
    for leaf in cap_catalog['entries']:
        m = leaf['metrics']
        lines.append(f"n={leaf['modulus']} k=1 shared_vars={leaf['variables']} aux=0 maxQ={m['maxQ']} "
            f"maxh={m['maxh']:g} maxJ={m['maxJ']:g} nnz={m['nnz']} edges={m['quadratic_terms']} "
            f"degree={m['max_degree']} Loffset={leaf['left_offset']} L={tuple(leaf['left_weights'])} "
            f"Roffset={leaf['right_offset']} R={tuple(leaf['right_weights'])}")
    SHARED_MAXQ2_CATALOG.with_suffix('.txt').write_text('\n'.join(lines) + '\n', encoding='utf-8')
    for recipe in recipes['entries']:
        leaf = compile_recipe(recipe, SHARED_CATALOG)
        if verify_valuation_components(leaf) != recipe['component_proof']:
            raise ValueError('post-publication recipe failed')
    after = json.loads(SHARED_CATALOG.read_bytes())
    if {e['modulus']: e for e in after['entries'] if e['modulus'] not in (27, 81)} != {
            p: e for p, e in old_entries.items() if p not in (27, 81)}:
        raise ValueError('unrelated shared entry changed')
    if protected != {p.name: sha(p) for p in read_only}:
        raise ValueError('read-only legacy catalog changed')
    atomic_json(output, dict(status='two_variable_first_shared_updates_and_Q2_profile_published',
        changes=changes, cap2_moduli=sorted(cap_points), independent_audits=proofs,
        old_shared_sha256=before_shared, new_shared_sha256=sha(SHARED_CATALOG),
        shared_maxQ2_sha256=sha(SHARED_MAXQ2_CATALOG), valuation_recipe_sha256=sha(VALUATION_CATALOG),
        unchanged_recipe_parents_fingerprinted=migrated, legacy_catalog_hashes_unchanged=protected,
        uniform_linear_compiler_proved=False))
    print(changes, 'Q2_MODULI', sorted(cap_points), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--snapshot', type=Path, required=True); p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); run(a.snapshot, a.output)

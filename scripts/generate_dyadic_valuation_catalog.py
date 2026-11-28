"""Generate small constructor RECIPES, not expanded easy-to-build QUBO caches.

Recipes have overlapping affine ports, so are not legacy disjoint radix rows.
Every recipe receives an exact component certificate; children up to21 bits
also receive a fresh full-cube audit. Parent snapshots are content-bound.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sat_qubo.dyadic_valuation_leaf import (
    free_unit_leaf, compile_valuation_leaf, verify_valuation_components,
    witness, metrics)
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json


SPECS = [(64, 2), (64, 4), (128, 2), (128, 4), (256, 2), (256, 4), (512, 2), (1024, 2)]


def full_cube_audit(leaf, maximum_variables=21):
    import numpy as np
    n, p, target = leaf['variables'], leaf['modulus'], leaf['target']
    if n > maximum_variables or p > 1024:
        raise ValueError('explicit independent cube-audit guard')
    covered = set(); zero_count = 0; gap = None
    for start in range(0, 1 << n, 4096):
        words = np.arange(start, min(start + 4096, 1 << n), dtype=np.uint64)
        bits = [((words >> i) & 1).astype(np.int64) for i in range(n)]
        E = np.full(len(words), leaf['constant'], dtype=np.int64)
        for bit, value in zip(bits, leaf['linear']):
            if value:
                E += value * bit
        for i, j, value in leaf['quadratic']:
            E += value * bits[i] * bits[j]
        operands = []
        for side in ('left', 'right'):
            values = np.full(len(words), leaf[side + '_offset'], dtype=np.int64)
            for bit, weight in zip(bits, leaf[side + '_weights']):
                if weight:
                    values += weight * bit
            operands.append(values % p)
        valid = operands[0] * operands[1] % p == target
        if np.any(E < 0) or np.any((E == 0) & ~valid):
            raise ValueError('independent whole-cube positivity or soundness failure')
        if np.any(~valid):
            value = int(E[~valid].min()); gap = value if gap is None else min(gap, value)
        for j in np.flatnonzero(E == 0):
            covered.add((int(operands[0][j]), int(operands[1][j]))); zero_count += 1
    expected = {(a, b) for a in range(p) for b in range(p) if a * b % p == target}
    if covered != expected:
        raise ValueError('independent complete semantic coverage failure')
    return dict(status='independent_full_child_cube_verified', assignments=1 << n,
                covered_semantic_pairs=len(covered), zero_states=zero_count,
                minimum_invalid_energy=gap, integer_arithmetic=True)


def load_parent(recipe, shared_path):
    """Materialize a recipe with an exact, content-bound finite unit parent."""
    if recipe['parent_kind'] == 'free_affine_unit_cube':
        return free_unit_leaf(recipe['residual_width'])
    raw = Path(shared_path).read_bytes()
    data = json.loads(raw)
    parent=next(e for e in data['entries'] if e['modulus'] == 1 << recipe['residual_width'])
    if 'parent_leaf_sha256' in recipe:
        if inverse_leaf_fingerprint(parent)!=recipe['parent_leaf_sha256']:
            raise ValueError('shared unit parent certificate changed; re-audit recipe')
    elif hashlib.sha256(raw).hexdigest() != recipe['parent_catalog_sha256']:
        raise ValueError('shared unit parent catalog changed; re-audit recipe')
    return parent


def compile_recipe(recipe, shared_path=None, *, bounded_fanout=None):
    parent = load_parent(recipe, shared_path)
    bounded = recipe['bounded_fanout'] if bounded_fanout is None else bounded_fanout
    if 'affine_branch_route' in recipe:
        from sat_qubo.dyadic_routed_valuation import compile_routed_valuation_leaf
        leaf = compile_routed_valuation_leaf(parent, recipe['valuation'],
            route=recipe['affine_branch_route'], bounded_fanout=bounded,
            preserve_maxq2=recipe.get('preserve_maxq2',False))
    else:
        leaf = compile_valuation_leaf(parent, recipe['valuation'], bounded_fanout=bounded)
    if leaf['modulus'] != recipe['modulus'] or leaf['target'] != recipe['target']:
        raise ValueError('recipe modulus or target mismatch')
    return leaf


def summary(payload):
    lines = ['# On-demand dyadic valuation recipes; overlapping affine ports, not disjoint radix entries.',
             '# These are NON-UNIT targets. They do not establish a linear unit-inverse compiler.',
             '# No expanded coefficient vectors are cached. maxQ excludes the energy constant.']
    for e in payload['entries']:
        m = e['metrics']
        lines.append(f"n={e['modulus']} k={e['target']} shared_vars={m['variables']} aux=0 "
                     f"maxQ={m['maxQ']} quadratic={m['quadratic_terms']} degree={m['max_degree']} "
                     f"4maxh={m['max_abs_h_times4']} 4maxJ={m['max_abs_J_times4']} "
                     f"parent=2^{e['residual_width']} t={e['valuation']} "
                     f"proof=components+{'full_cube' if e.get('cube_audit') else 'all_semantic_witnesses'}"
                     + (' routing=affine_branch' if 'affine_branch_route' in e else '')
                     + (' polarity=maxQ2' if e.get('preserve_maxq2') else ''))
    return '\n'.join(lines) + '\n'


def run(shared, output):
    if output.exists():
        raise ValueError('fresh content-bound recipe output required')
    began = time.monotonic(); raw = shared.read_bytes()
    source_hash = hashlib.sha256(raw).hexdigest(); entries = []
    for p, target in SPECS:
        t = target.bit_length() - 1
        q = p.bit_length() - 1 - t
        recipe = dict(modulus=p, target=target, residual_width=q, valuation=t,
                      parent_kind='free_affine_unit_cube' if q <= 6 else 'shared_unit_catalog',
                      bounded_fanout=False)
        if q > 6:
            recipe['parent_catalog_sha256'] = source_hash
            recipe['parent_leaf_sha256'] = inverse_leaf_fingerprint(next(
                e for e in json.loads(raw)['entries'] if e['modulus']==1<<q))
        leaf = compile_recipe(recipe, shared)
        proof = verify_valuation_components(leaf)
        witness_count = 0
        for a in range(p):
            for b in range(p):
                if a * b % p == target:
                    witness(leaf, a, b); witness_count += 1
        if witness_count != proof['valid_semantic_pairs']:
            raise ValueError('constructive completeness count mismatch')
        recipe.update(metrics=metrics(leaf), component_proof=proof,
                      every_semantic_pair_constructively_replayed=witness_count)
        if leaf['variables'] <= 21:
            recipe['cube_audit'] = full_cube_audit(leaf)
        bounded = compile_recipe(recipe, shared, bounded_fanout=True)
        recipe['bounded_fanout_variant'] = dict(metrics=metrics(bounded),
                                               component_proof=verify_valuation_components(bounded))
        entries.append(recipe)
        print(p, target, recipe['metrics'], flush=True)
    payload = dict(format='cryptoqubo.dyadic-valuation-constructor-catalog.v1',
        interface='two_overlapping_linear_residue_decoders',
        recipe_catalog_not_expanded_QUBO_database=True,
        uniform_linear_unit_inverse_compiler_proved=False,
        source_shared_catalog_sha256=source_hash, entries=entries,
        seconds=time.monotonic() - began)
    atomic_json(output, payload)
    output.with_suffix('.txt').write_text(summary(payload), encoding='utf-8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--shared', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    run(args.shared, args.output)

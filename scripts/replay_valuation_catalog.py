"""Local-independent recipe replay, baseline comparisons, and sparse scaling."""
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
    compile_valuation_leaf, compile_catalog_valuation_leaf, free_unit_leaf,
    verify_valuation_components, metrics, witness)
from sat_qubo.modular_cache import load_modular_cache, _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import quotient_candidate
from scripts.generate_dyadic_valuation_catalog import compile_recipe, full_cube_audit, summary
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(recipes, shared, main, output):
    if output.exists():
        raise ValueError('fresh independent replay output required')
    began = time.monotonic(); data = json.loads(recipes.read_bytes()); records = []
    for recipe in data['entries']:
        leaf = compile_catalog_valuation_leaf(recipe['modulus'], recipe['target'], path=recipes,
                                               shared_path=shared)
        proof = verify_valuation_components(leaf)
        if proof != recipe['component_proof'] or metrics(leaf) != recipe['metrics']:
            raise ValueError('fresh construction or component proof differs')
        if recipe.get('cube_audit') and full_cube_audit(leaf) != recipe['cube_audit']:
            raise ValueError('fresh full-cube audit differs')
        parent = compile_recipe(recipe, shared, bounded_fanout=True)
        if (metrics(parent) != recipe['bounded_fanout_variant']['metrics']
                or verify_valuation_components(parent) != recipe['bounded_fanout_variant']['component_proof']):
            raise ValueError('bounded-fanout variant differs')
        p, target = leaf['modulus'], leaf['target']; count = 0
        for a in range(p):
            for b in range(p):
                if a * b % p == target:
                    witness(leaf, a, b); count += 1
        if count != recipe['every_semantic_pair_constructively_replayed']:
            raise ValueError('constructive semantic witness count differs')
        records.append(dict(modulus=p, target=target, metrics=metrics(leaf), witnesses=count,
                            cube_assignments=recipe.get('cube_audit', {}).get('assignments')))
    if recipes.with_suffix('.txt').read_text(encoding='utf-8') != summary(data):
        raise ValueError('recipe TXT does not match JSON')
    cache = load_modular_cache(main); comparisons = []
    for target, q in ((2, 5), (4, 4)):
        baseline = quotient_candidate(64, cache[64, target, False]); baseline['target'] = target
        constant, linear, pairs = _zero_auxiliary_terms(baseline['coefficients'], baseline['variables'])
        baseline.update(constant=constant, linear=linear,
                        quadratic=[[i, j, v] for (i, j), v in pairs.items() if v])
        old_audit = full_cube_audit(baseline)
        new = compile_valuation_leaf(free_unit_leaf(q), target.bit_length() - 1)
        old_stats, new_stats = metrics(baseline), metrics(new)
        if (new_stats['variables'], new_stats['maxQ']) >= (old_stats['variables'], old_stats['maxQ']):
            raise ValueError('claimed native-variable/coefficient improvement is absent')
        comparisons.append(dict(modulus=64, target=target, old_shared_alias_metrics=old_stats,
            old_complete_cube_audit=old_audit, new_shared_metrics=new_stats,
            NOT_a_legacy_disjoint_radix_replacement=True,
            total_factoring_adapter_cost_NOT_measured=True))
    scaling = []
    for r in (256, 512, 1024, 2048, 4096):
        started = time.monotonic()
        leaf = compile_valuation_leaf(free_unit_leaf(1), r - 1, bounded_fanout=True)
        proof = verify_valuation_components(leaf); stats = metrics(leaf)
        if (stats['variables'] != 3 * r - 3 or stats['quadratic_terms'] != 4 * r - 5
                or stats['maxQ'] != 2 or stats['max_degree'] > 4):
            raise ValueError('closed-form top-valuation bound failed')
        for i in (0, 1, r // 2, r - 2, r - 1):
            witness(leaf, (3 << i) % leaf['modulus'], (5 << (r - 1 - i)) % leaf['modulus'])
        scaling.append(dict(exponent=r, target='2^(r-1), NOT unit target1', metrics=stats,
                            exact_component_proof=True, seconds=time.monotonic() - started))
    report = dict(format='cryptoqubo.valuation-recipe-independent-replay.v1',
        status='all_recipes_components_cubes_witnesses_and_large_sparse_family_replayed',
        recipes_sha256=hashlib.sha256(recipes.read_bytes()).hexdigest(),
        parent_catalog_sha256=hashlib.sha256(shared.read_bytes()).hexdigest(),
        main_catalog_sha256=hashlib.sha256(main.read_bytes()).hexdigest(),
        recipes=records, native_baseline_comparisons=comparisons, fixed_residual_width_scaling=scaling,
        uniform_linear_unit_inverse_compiler_proved=False,
        legacy_main_catalog_mutated=False, seconds=time.monotonic() - began)
    atomic_json(output, report)
    print(report['status'], report['seconds'], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('recipes', 'shared', 'main', 'output'):
        parser.add_argument('--' + name, type=Path, required=True)
    args = parser.parse_args()
    run(args.recipes, args.shared, args.main, args.output)

"""Publish new on-demand recipes only after matching independent local replay."""
from pathlib import Path
import argparse
import hashlib
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from sat_qubo.dyadic_valuation_leaf import VALUATION_CATALOG
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG
from scripts.generate_dyadic_valuation_catalog import summary
from scripts.polish_streaming_fixed_leaf import atomic_json


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(recipes, server_replay, local_replay, output):
    if output.exists() or VALUATION_CATALOG.exists() or VALUATION_CATALOG.with_suffix('.txt').exists():
        raise ValueError('refusing to replace an existing recipe publication')
    source = json.loads(recipes.read_bytes())
    server = json.loads(server_replay.read_bytes()); local = json.loads(local_replay.read_bytes())
    required = 'all_recipes_components_cubes_witnesses_and_large_sparse_family_replayed'
    for report in (server, local):
        if (report['status'] != required or report['recipes_sha256'] != sha(recipes)
                or report['main_catalog_sha256'] != sha(DEFAULT_MODULAR_CACHE)
                or report['parent_catalog_sha256'] != sha(SHARED_CATALOG)
                or report['uniform_linear_unit_inverse_compiler_proved']):
            raise ValueError('source-bound completed independent replay required')
    for key in ('recipes', 'native_baseline_comparisons'):
        if server[key] != local[key]:
            raise ValueError('independent replay differs')
    strip_times = lambda rows: [{k: v for k, v in r.items() if k != 'seconds'} for r in rows]
    if strip_times(server['fixed_residual_width_scaling']) != strip_times(local['fixed_residual_width_scaling']):
        raise ValueError('independent sparse scaling proof differs')
    if len(source['entries']) != 8 or any(r['target'] == 1 for r in source['entries']):
        raise ValueError('reviewed eight non-unit recipe scope required')
    companions = [DEFAULT_MODULAR_CACHE, DEFAULT_MODULAR_CACHE.with_suffix('.txt'),
                  ROOT / 'sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json', SHARED_CATALOG]
    before = {str(p.relative_to(ROOT)): sha(p) for p in companions}
    atomic_json(VALUATION_CATALOG, source)
    VALUATION_CATALOG.with_suffix('.txt').write_text(summary(source), encoding='utf-8')
    if before != {str(p.relative_to(ROOT)): sha(p) for p in companions}:
        raise ValueError('legacy catalog changed during publication')
    report = dict(status='eight_independently_replayed_nonunit_recipes_published',
                  recipe_catalog=str(VALUATION_CATALOG.relative_to(ROOT)),
                  recipe_catalog_sha256=sha(VALUATION_CATALOG),
                  server_replay_sha256=sha(server_replay), local_replay_sha256=sha(local_replay),
                  legacy_catalog_hashes_unchanged=before,
                  expanded_coefficient_vectors_cached=False,
                  new_unit_moduli=0, uniform_linear_unit_inverse_compiler_proved=False)
    atomic_json(output, report)
    print(report['status'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('recipes', 'server-replay', 'local-replay', 'output'):
        p.add_argument('--' + name, type=Path, required=True)
    a = p.parse_args()
    run(a.recipes, a.server_replay, a.local_replay, a.output)

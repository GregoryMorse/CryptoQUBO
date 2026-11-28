"""Measure exact COPY bridges without confusing shared and disjoint counts."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.disjoint_shared_inverse_leaf import compile_copy_compositional_leaf
from scripts.publish_contextual_dyadic_lifts import legacy_entry
from scripts.generate_qubo_mod_cache import cache_entry_score
from sat_qubo.modular_cache import load_modular_cache, _entry_record
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(candidates, main, output):
    if output.exists():
        raise ValueError('fresh finite COPY interface report required')
    data = json.loads(candidates.read_bytes()); p = data['modulus']
    old = load_modular_cache(main)[p, 1, False]; results = []
    for field in ('candidate', 'variable_first_candidate'):
        if field not in data:
            continue
        leaf = data[field]
        if not leaf['left_offset'] or not leaf['right_offset']:
            results.append(dict(field=field, status='two_nonzero_offset_bridge_not_applicable')); continue
        copied = compile_copy_compositional_leaf(leaf)
        entry = legacy_entry(copied)
        results.append(dict(field=field, status='exact_nonnegative_COPY_and_offset_bridge_verified',
            source_variables=leaf['variables'], disjoint_variables=copied['existing_variables'],
            before_score=cache_entry_score(old), after_score=cache_entry_score(entry),
            strict_catalog_improvement=cache_entry_score(entry) < cache_entry_score(old),
            proposed_entry=_entry_record((p, 1, False), entry), copied_record=copied))
    atomic_json(output, dict(status='finite_COPY_interfaces_checked', modulus=p, records=results,
        candidate_report_sha256=hashlib.sha256(candidates.read_bytes()).hexdigest(),
        main_catalog_sha256=hashlib.sha256(main.read_bytes()).hexdigest(), production_catalog_mutated=False))
    print(p, [(r['field'], r.get('after_score'), r.get('strict_catalog_improvement')) for r in results], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('candidates', 'main', 'output'):
        p.add_argument('--' + name, type=Path, required=True)
    a = p.parse_args(); run(a.candidates, a.main, a.output)

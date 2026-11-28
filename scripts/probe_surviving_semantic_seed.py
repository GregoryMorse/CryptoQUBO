"""Resolve the seed-pool survivor with semantic shells before any longer solve."""
from pathlib import Path
import argparse
import hashlib
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.semantic_quadratic_oracle import local_query, classify
from scripts.probe_small_parent_repairs import prove
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(pool, decoder, kernel, parent, output):
    d, dec, k, p = (json.loads(path.read_text()) for path in (pool, decoder, kernel, parent))
    if (output.exists() or any(d['source_sha256'][name] != hashlib.sha256(path.read_bytes()).hexdigest()
            for name, path in (('decoder', decoder), ('kernel', kernel), ('parent', parent)))):
        raise ValueError('fresh source-bound surviving seed probe required')
    survivors = [(i, row) for i, row in enumerate(d['records']) if row.get('survived_bounded_oracle_NOT_a_certificate')]
    result = dict(status='semantic_pool_survivor_probe', source_pool_sha256=hashlib.sha256(pool.read_bytes()).hexdigest(),
                  cases=[], global_feasibility_NOT_proved=True, catalog_mutated=False)
    for index, row in survivors[:3]:
        q = row['coefficients']
        case = dict(pool_record=index, coefficients=q, maxQ=row['maxQ'])
        result['cases'].append(case)
        case['radius_three'] = local_query(q, 40, dec['decoder'], k['complete_good_zero_words'], seconds=10)
        atomic_json(output, result)
        if case['radius_three'].get('counterexample'):
            continue
        # This stronger parent-gap query is useful only if certified. A SAT
        # witness at an extra valid zero is explicitly NOT a semantic failure.
        proof = prove(p['parent_coefficients'], q, 40, output.with_suffix('.strict.json'), seconds=12)
        case['strict_parent_gap'] = proof
        if proof.get('word') is not None:
            case['strict_witness_semantic_classification'] = classify(q, proof['word'], 40, dec['decoder'])
        atomic_json(output, result)
    result['status'] = 'semantic_pool_survivor_probe_finished_NOT_global_feasibility'
    atomic_json(output, result)
    print(result['status'], [(c['maxQ'], c['radius_three'].get('counterexample'), c.get('strict_parent_gap', {}).get('status'))
                             for c in result['cases']], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('pool', 'decoder', 'kernel', 'parent', 'output'):
        parser.add_argument('--' + name, type=Path, required=True)
    args = parser.parse_args()
    run(args.pool, args.decoder, args.kernel, args.parent, args.output)

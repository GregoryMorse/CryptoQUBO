"""Exact scalar-family exclusions from independently decoded pool failures."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.audit_semantic_integer_search import literal_witness
from scripts.audit_small_parent_repair_floor import derive
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(pool, survivor, parent, decoder, output):
    paths = dict(pool=pool, survivor=survivor, parent=parent, decoder=decoder)
    hashes = {key: hashlib.sha256(path.read_bytes()).hexdigest() for key, path in paths.items()}
    d, s, p, dec = (json.loads(paths[key].read_text()) for key in paths)
    if (output.exists() or s['source_pool_sha256'] != hashes['pool']
            or d['source_sha256']['parent'] != hashes['parent']
            or d['source_sha256']['decoder'] != hashes['decoder']):
        raise ValueError('fresh source-bound scalar-family audit required')
    P = np.asarray(p['parent_coefficients'], dtype=np.int64)
    cases = []
    for i, row in enumerate(d['records']):
        witness = row.get('whole_cube_oracle', {}).get('counterexample')
        if witness:
            cases.append((i, row, witness))
    for case in s['cases']:
        witness = case.get('radius_three', {}).get('counterexample')
        if witness:
            cases.append((case['pool_record'], d['records'][case['pool_record']], witness))
    records = []
    for index, row, witness in cases:
        Q = np.asarray(row['coefficients'], dtype=np.int64)
        replay = literal_witness(Q, witness['word'], 40, dec['decoder'], witness)
        original = Q - row['parent_multiplier'] * P
        floor = derive(tuple(map(int, P)), tuple(map(int, original)), witness['word'], 40, 128, replay['threshold'])
        records.append(dict(pool_record=index, source_record_index=row['source_record_index'],
                            tested_parent_multiplier=row['parent_multiplier'],
                            exact_witness=replay, exact_scalar_family_floor=floor))
    result = dict(status='semantic_scalar_family_floors_independently_replayed', source_sha256=hashes,
                  records=records, scope='These fixed P,Q scalar families only; NOT other integer separators or charts.',
                  global_feasibility_NOT_proved=True, catalog_mutated=False)
    atomic_json(output, result)
    print(result['status'], [(r['source_record_index'], r['exact_scalar_family_floor']['nonconstant_maxQ_necessary_lower_bound_integer'])
                             for r in records], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('pool', 'survivor', 'parent', 'decoder', 'output'):
        parser.add_argument('--' + name, type=Path, required=True)
    args = parser.parse_args()
    run(args.pool, args.survivor, args.parent, args.decoder, args.output)

"""Independent API replay of the actual published35-port catalog material."""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_round244_1024 import shared_summary
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, compile_shared_inverse_leaf, metrics, residues, inverse_leaf_fingerprint


def run(output):
    if output.exists():
        raise ValueError('fresh independent published API receipt required')
    start = time.monotonic()
    payload = json.loads(SHARED_CATALOG.read_bytes())
    metadata = next(p for p in payload['entries'] if p['modulus'] == 16384)
    receipt_path = (ROOT/metadata['independent_replay_receipt']).resolve()
    if not receipt_path.is_relative_to(ROOT):
        raise ValueError('local publication receipt must remain in the repository')
    receipt = json.loads(receipt_path.read_bytes())
    if sha(SHARED_CATALOG) != receipt['new_shared_sha256'] or sha(SHARED_CATALOG.with_suffix('.txt')) != receipt['new_shared_TXT_sha256']:
        raise ValueError('published catalog hash differs from the verified receipt')
    if shared_summary(payload) != SHARED_CATALOG.with_suffix('.txt').read_text():
        raise ValueError('published compact TXT is not an exact rendering of JSON')
    if receipt['protected_catalog_hashes'] != {name: sha(SHARED_CATALOG.with_name(name)) for name in receipt['protected_catalog_hashes']}:
        raise ValueError('an unrelated protected catalog changed')
    primary = compile_shared_inverse_leaf(16384)
    low = compile_shared_inverse_leaf(16384, coefficient_cap=6)
    expected_Q = receipt['metrics']['maxQ']
    capped = compile_shared_inverse_leaf(16384, coefficient_cap=expected_Q)
    scaled = compile_shared_inverse_leaf(16384, target=3)
    expected_low_variables = 35 if expected_Q <= 6 else 36
    if ((primary['variables'], metrics(primary)['maxQ'], low['variables'], metrics(low)['maxQ']) != (35, expected_Q, expected_low_variables, 6)
            or inverse_leaf_fingerprint(primary) != receipt['candidate_fingerprint']
            or inverse_leaf_fingerprint(capped) != inverse_leaf_fingerprint(primary)):
        raise ValueError('published default or coefficient-cap API selection changed')
    if primary['verification']['unit_pairs'] != 8192 or primary['verification']['invalid_semantic_gap'] != 1:
        raise ValueError('published complete arithmetic/gap proof changed')
    pairs = set()
    for word in primary['verification']['all_zero_words']:
        x, y = residues(scaled, [word >> i & 1 for i in range(35)])
        if x*y % 16384 != 3:
            raise ValueError('published scaled target changed a unit witness')
        pairs.add((x, y))
    if pairs != {(x, 3*pow(x, -1, 16384) % 16384) for x in range(1, 16384, 2)}:
        raise ValueError('published target3 coverage incomplete')
    atomic_json(output, dict(status='actual_published_general_count_API_verified',
        primary_variables=35, primary_metrics=metrics(primary), cap6_variables=expected_low_variables,
        unit_pairs=8192, exact_invalid_gap=1, target3_complete=True,
        JSON_sha256=sha(SHARED_CATALOG), TXT_sha256=sha(SHARED_CATALOG.with_suffix('.txt')),
        protected_catalog_hashes_unchanged=True, seconds=time.monotonic()-start,
        uniform_linear_compiler_proved=False))
    print('PUBLISHED35_API_VERIFIED', 35, expected_Q, 'seconds', time.monotonic()-start, flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output)

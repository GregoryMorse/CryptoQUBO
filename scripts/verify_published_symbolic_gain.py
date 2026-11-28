"""Fresh actual-catalog API replay after publishing the 42-variable count leaf."""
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
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, compile_shared_inverse_leaf, inverse_leaf_fingerprint, metrics, residues


def run(output, publication_directory):
    if output.exists():
        raise ValueError('fresh published API receipt required')
    started = time.monotonic()
    base = publication_directory.resolve()
    if not base.is_relative_to(ROOT):
        raise ValueError('publication receipts must remain inside this workspace')
    admission = json.loads((base/'admission.json').read_bytes())
    publication = json.loads((base/'publication.json').read_bytes())
    if (sha(SHARED_CATALOG) != publication['JSON_sha256']
            or sha(SHARED_CATALOG.with_suffix('.txt')) != publication['TXT_sha256']):
        raise ValueError('actual published catalog differs from independent receipt')
    payload = json.loads(SHARED_CATALOG.read_bytes())
    if shared_summary(payload) != SHARED_CATALOG.with_suffix('.txt').read_text(encoding='utf-8'):
        raise ValueError('actual published TXT does not exactly match JSON')
    current = compile_shared_inverse_leaf(32768)
    cap7 = compile_shared_inverse_leaf(32768, coefficient_cap=7)
    cap8 = compile_shared_inverse_leaf(32768, coefficient_cap=8)
    scaled = compile_shared_inverse_leaf(32768, target=3)
    if (inverse_leaf_fingerprint(current) != admission['candidate_fingerprint']
            or inverse_leaf_fingerprint(cap8) != admission['candidate_fingerprint']
            or (cap7['variables'], metrics(cap7)['maxQ']) != (43, 7)
            or current['verification']['unit_pairs'] != 16384
            or current['verification']['invalid_semantic_gap'] != 1):
        raise ValueError('actual published default/cap/arithmetic proof changed')
    covered = {residues(scaled, [word >> i & 1 for i in range(42)])
               for word in current['verification']['all_zero_words']}
    if covered != {(x, 3*pow(x, -1, 32768)%32768) for x in range(1, 32768, 2)}:
        raise ValueError('actual published target3 coverage failed')
    protected = publication['eight_other_catalog_hashes_unchanged']
    if protected != {name:sha(SHARED_CATALOG.with_name(name)) for name in protected}:
        raise ValueError('unrelated catalog changed')
    atomic_json(output, dict(status='actual_published42_default_cap_target_API_verified',
        variables=42, auxiliary_bits=0, metrics=metrics(current), unit_pairs=16384,
        exact_invalid_gap=1, cap7_variables=43, cap7_maxQ=7, target3_complete=True,
        JSON_sha256=sha(SHARED_CATALOG), TXT_sha256=sha(SHARED_CATALOG.with_suffix('.txt')),
        eight_other_catalogs_unchanged=True, seconds=time.monotonic()-started,
        uniform_linear_compiler_proved=False))
    print('PUBLISHED42_API_VERIFIED', metrics(current), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--publication-directory', type=Path, default=ROOT/'research_results/compact_campaign_20261001/round2328')
    a = p.parse_args()
    run(a.output.resolve(), a.publication_directory)

"""Post-arithmetic-lineage catalog epoch; historical producer hashes stay fixed."""
import json
from scripts.admitted_count_source import ROOT, _load_epoch
from scripts.witness_orbit_refresh_source import (EXPECTED as PRIOR_EPOCH, CURRENT_FP, PRIME_FPS,
    PUBLICATION as PRIME_PUBLICATION, validate_publication as validate_prime_publication)
from scripts.coordinate_refresh_source import ORIGIN_EPOCH
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint

EXPECTED = '4764807e9cdd2c8c1f1121a3d07c40ddffce642ac16b454b80e0ccb732c6bd4e'
LEAF49_FP = '513c54479cb8db12038f27a76a417ed0fa8bb28e74b3011ecb4d16b476c9abda'
LOW49_FP = 'df399d5e0b19b0342d3639ef4a00a2fa38cd37013c86d191a5371ca3b447018e'
PUBLICATION = ROOT/'research_results/compact_campaign_20261001/round2478/publication.json'


def validate_publication(receipt):
    rows = receipt.get('records', [])
    if (receipt.get('status') != 'independently_verified_arithmetic_lineage_gains_published'
            or receipt.get('old_JSON_sha256') != PRIOR_EPOCH or receipt.get('JSON_sha256') != EXPECTED
            or receipt.get('unchanged_frontier_fingerprint') != CURRENT_FP or len(rows) != 1
            or rows[0].get('modulus') != 49 or rows[0].get('candidate_fingerprint') != LEAF49_FP
            or not any(p.get('fingerprint') == LOW49_FP for p in rows[0].get('retained_cap_frontier', []))):
        raise ValueError('reviewed 49 arithmetic-lineage gain and original low-Q fallback required')


def validate_current_catalog():
    validate_prime_publication(json.loads(PRIME_PUBLICATION.read_bytes()))
    validate_publication(json.loads(PUBLICATION.read_bytes()))
    if sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('post-arithmetic-lineage catalog epoch changed')
    payload = json.loads(SHARED_CATALOG.read_bytes())
    for modulus, fp in {**PRIME_FPS, 49: LEAF49_FP, 32768: CURRENT_FP}.items():
        if inverse_leaf_fingerprint(next(p for p in payload['entries'] if p['modulus'] == modulus)) != fp:
            raise ValueError('reviewed prime, prime-power or dyadic material changed')
    if not any(inverse_leaf_fingerprint(p) == LOW49_FP for p in payload['coefficient_frontier_variants']):
        raise ValueError('original 49 lower-coefficient option missing')


def load(modulus=32768):
    validate_current_catalog()
    state = _load_epoch(modulus, EXPECTED, CURRENT_FP,
        ROOT/'research_results/compact_campaign_20261001/round2338/admission.json',
        ROOT/'research_results/compact_campaign_20261001/round2336/polish.json',
        admission_catalog_sha256=ORIGIN_EPOCH)
    for path in (PRIME_PUBLICATION, PUBLICATION):
        state['source_hashes'][path.relative_to(ROOT).as_posix()] = sha(path)
    state['original_dyadic_admission_catalog_epoch'] = ORIGIN_EPOCH
    return state

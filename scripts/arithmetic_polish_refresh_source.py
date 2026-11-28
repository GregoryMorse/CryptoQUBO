"""Post-polish arithmetic catalog epoch, retaining all historical proof epochs."""
import json
from scripts.admitted_count_source import ROOT,_load_epoch
from scripts.arithmetic_lineage_refresh_source import (EXPECTED as PRIOR_EPOCH, CURRENT_FP, PRIME_FPS,
    LOW49_FP, PUBLICATION as FIRST49_PUBLICATION, validate_publication as validate_first49_publication)
from scripts.witness_orbit_refresh_source import PUBLICATION as PRIME_PUBLICATION,validate_publication as validate_prime_publication
from scripts.coordinate_refresh_source import ORIGIN_EPOCH
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint

EXPECTED='e83733720860eb47cbdb25a37a448716cbebd6c0717d9c8826aed693ba281b0a'
LEAF49_FP='e8cc420b2b0ef52a6f99258cd7238c1089f67ac7d606fd63c87f6aee523178dc'
PUBLICATION=ROOT/'research_results/compact_campaign_20261001/round2486/publication.json'


def validate_publication(receipt):
    rows=receipt.get('records',[])
    if(receipt.get('status')!='independently_verified_arithmetic_lineage_gains_published'
            or receipt.get('JSON_sha256')!=EXPECTED or receipt.get('old_JSON_sha256')!=PRIOR_EPOCH
            or receipt.get('unchanged_frontier_fingerprint')!=CURRENT_FP or len(rows)!=1
            or rows[0].get('modulus')!=49 or rows[0].get('candidate_fingerprint')!=LEAF49_FP
            or not any(p.get('fingerprint')==LOW49_FP for p in rows[0].get('retained_cap_frontier',[]))):
        raise ValueError('reviewed polished 49 publication and original low-Q fallback required')


def validate_current_catalog():
    validate_prime_publication(json.loads(PRIME_PUBLICATION.read_bytes()))
    validate_first49_publication(json.loads(FIRST49_PUBLICATION.read_bytes()))
    validate_publication(json.loads(PUBLICATION.read_bytes()))
    if sha(SHARED_CATALOG)!=EXPECTED:raise ValueError('post-arithmetic-polish catalog epoch changed')
    payload=json.loads(SHARED_CATALOG.read_bytes())
    for m,fp in {**PRIME_FPS,49:LEAF49_FP,32768:CURRENT_FP}.items():
        if inverse_leaf_fingerprint(next(p for p in payload['entries']if p['modulus']==m))!=fp:
            raise ValueError('reviewed prime,prime-power or large dyadic material changed')
    if not any(inverse_leaf_fingerprint(p)==LOW49_FP for p in payload['coefficient_frontier_variants']):
        raise ValueError('original 49/Q39 fallback lost')


def load(modulus=32768):
    validate_current_catalog()
    state=_load_epoch(modulus,EXPECTED,CURRENT_FP,
        ROOT/'research_results/compact_campaign_20261001/round2338/admission.json',
        ROOT/'research_results/compact_campaign_20261001/round2336/polish.json',admission_catalog_sha256=ORIGIN_EPOCH)
    for path in(PRIME_PUBLICATION,FIRST49_PUBLICATION,PUBLICATION):
        state['source_hashes'][path.relative_to(ROOT).as_posix()]=sha(path)
    state['original_dyadic_admission_catalog_epoch']=ORIGIN_EPOCH
    return state

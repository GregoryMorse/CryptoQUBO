"""Explicit post-ANY-witness epoch; no historical source hashes are changed."""
import json
from scripts.admitted_count_source import ROOT,_load_epoch
from scripts.coordinate_refresh_source import EXPECTED as PRIOR_EPOCH,ORIGIN_EPOCH,CURRENT_FP
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint

EXPECTED='e3e97da181254a8cee48b1ba0ebe696dc28eda72754bdaa38def4a19a547f6b6'
PRIME_FPS={59:'17fb0103b67f881b9b26f911094224d4fcc923b7e48516c76a068aa11a3b45b5',
           61:'cf2ee5e0052c7a9c02ee08c0f62b00578dd52484c9e2587b26f811b560401284'}
PUBLICATION=ROOT/'research_results/compact_campaign_20261001/round2464/publication.json'


def validate_publication(receipt):
    if(receipt.get('status')!='independently_verified_witness_orbit_gains_published'
            or receipt.get('old_JSON_sha256')!=PRIOR_EPOCH or receipt.get('JSON_sha256')!=EXPECTED
            or receipt.get('unchanged_frontier_fingerprint')!=CURRENT_FP or len(receipt.get('records',[]))!=2
            or {r['modulus']:r['candidate_fingerprint']for r in receipt['records']}!=PRIME_FPS):
        raise ValueError('reviewed alternate-witness prime gains and unchanged dyadic frontier required')


def validate_current_catalog():
    validate_publication(json.loads(PUBLICATION.read_bytes()))
    if sha(SHARED_CATALOG)!=EXPECTED:raise ValueError('post-witness catalog epoch changed')
    payload=json.loads(SHARED_CATALOG.read_bytes())
    for modulus,fp in {**PRIME_FPS,32768:CURRENT_FP}.items():
        point=next(p for p in payload['entries']if p['modulus']==modulus)
        if inverse_leaf_fingerprint(point)!=fp:raise ValueError('reviewed prime/dyadic polynomial material changed')


def load(modulus=32768):
    validate_current_catalog()
    state=_load_epoch(modulus,EXPECTED,CURRENT_FP,
        ROOT/'research_results/compact_campaign_20261001/round2338/admission.json',
        ROOT/'research_results/compact_campaign_20261001/round2336/polish.json',
        admission_catalog_sha256=ORIGIN_EPOCH)
    state['source_hashes'][PUBLICATION.relative_to(ROOT).as_posix()]=sha(PUBLICATION)
    state['original_dyadic_admission_catalog_epoch']=ORIGIN_EPOCH
    return state

"""Explicit post-real-coordinate epoch; the large dyadic source is unchanged.

Historical pinned producer epochs remain immutable. New continuations may
use this wrapper, which replays both prime publications and the original
42-port/35-parent admission rather than changing old expected hashes.
"""
import json
from scripts.admitted_count_source import ROOT,_load_epoch
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.refreshed_count_source import EXPECTED as PRIOR_EPOCH,ORIGIN_EPOCH,CURRENT_FP
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint

EXPECTED='a6c6af8cd72a725e25e3851fd5c01ad3dbc42a648feba83e5f9f1850665922d4'
INTERMEDIATE='b933c761f774f6fcd2cbde69b75bec6d61946ecb7825bc0675abf36c570c4e22'
PRIME59_FP='30ad929d0f1b5eb30c72ee06be0e7b2995359d4252e75a7041b52b09c7450663'
PUBLICATION=ROOT/'research_results/compact_campaign_20261001/round2440/publication.json'
LOWQ=ROOT/'research_results/compact_campaign_20261001/round2442/publication.json'


def validate_publications(main,low):
    if (main.get('status')!='independently_verified_real_coordinate_gains_published'
            or main.get('JSON_sha256')!=INTERMEDIATE or main.get('old_JSON_sha256')!=PRIOR_EPOCH
            or main.get('unchanged_frontier_fingerprint')!=CURRENT_FP
            or len(main.get('records',[]))!=1 or main['records'][0].get('modulus')!=59
            or main['records'][0].get('candidate_fingerprint')!=PRIME59_FP
            or low.get('status')!='independent_original_lowQ_option_preserved'
            or low.get('old_JSON_sha256')!=INTERMEDIATE or low.get('JSON_sha256')!=EXPECTED
            or low.get('unchanged_primary59_fingerprint')!=PRIME59_FP
            or low.get('legacy_option_metrics',{}).get('maxQ')!=98):
        raise ValueError('reviewed real-coordinate and low-Q publications required')


def validate_current_catalog():
    validate_publications(json.loads(PUBLICATION.read_bytes()),json.loads(LOWQ.read_bytes()))
    if sha(SHARED_CATALOG)!=EXPECTED:raise ValueError('post-coordinate catalog epoch changed')
    payload=json.loads(SHARED_CATALOG.read_bytes())
    for modulus,fp in ((59,PRIME59_FP),(32768,CURRENT_FP)):
        leaf=next(p for p in payload['entries']if p['modulus']==modulus)
        if inverse_leaf_fingerprint(leaf)!=fp:raise ValueError('reviewed prime or unchanged dyadic material changed')


def load(modulus=32768):
    validate_current_catalog()
    state=_load_epoch(modulus,EXPECTED,CURRENT_FP,
        ROOT/'research_results/compact_campaign_20261001/round2338/admission.json',
        ROOT/'research_results/compact_campaign_20261001/round2336/polish.json',
        admission_catalog_sha256=ORIGIN_EPOCH)
    for path in(PUBLICATION,LOWQ):state['source_hashes'][path.relative_to(ROOT).as_posix()]=sha(path)
    state['original_dyadic_admission_catalog_epoch']=ORIGIN_EPOCH
    return state

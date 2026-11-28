"""Explicit post-prime-polish epoch: the large dyadic source is UNCHANGED.

Do not overwrite historical source hashes. The current JSON is pinned to
the independently admitted prime refresh; the 42-port entry, 35-port parent,
all count/readout archives, and original dyadic admission are separately
fingerprint/hash bound and fully replayed by _load_epoch.
"""
import json
from scripts.admitted_count_source import ROOT,_load_epoch
from scripts.publish_signed_trit_circuit_gain import sha

EXPECTED = '9a313ae5d3542664a254a9e9196669310cabdc178163195645e6683f2b9d5a74'
ORIGIN_EPOCH = 'b752d072cd9e2c584bb95a784bf84a454bf54a34e9b030d88ef6b9ece39757ee'
CURRENT_FP = '246d35a19cf409a39b40564f551f970773575802c9868410c79d8621ab413789'
PUBLICATION = ROOT/'research_results/compact_campaign_20261001/round2364/publication.json'


def validate_publication(receipt):
    if (receipt.get('status') != 'two_independently_verified_prime_polish_gains_published'
            or receipt.get('JSON_sha256') != EXPECTED or receipt.get('old_JSON_sha256') != ORIGIN_EPOCH
            or receipt.get('unchanged_frontier_fingerprint') != CURRENT_FP
            or len(receipt.get('records',[])) != 2
            or {r['modulus']:r['candidate_fingerprint'] for r in receipt.get('records',[])} != {
                43:'8ac23aaa3bfefa90e8d361ce7c4a6430a4be786f255a0d7783c0a8f885c5b1f9',
                47:'f22ec7add298141e7cfa33eafef52d6f27a02a0a94e9365963900fbfce8d0e29'}):
        raise ValueError('reviewed prime-refresh publication and unchanged dyadic source required')


def load(modulus=32768):
    validate_publication(json.loads(PUBLICATION.read_bytes()))
    state = _load_epoch(modulus,EXPECTED,CURRENT_FP,
        ROOT/'research_results/compact_campaign_20261001/round2338/admission.json',
        ROOT/'research_results/compact_campaign_20261001/round2336/polish.json',
        admission_catalog_sha256=ORIGIN_EPOCH)
    state['source_hashes'][PUBLICATION.relative_to(ROOT).as_posix()] = sha(PUBLICATION)
    state['original_dyadic_admission_catalog_epoch'] = ORIGIN_EPOCH
    return state

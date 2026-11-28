"""Pinned119-form epoch after independent same-width coefficient-variant gain."""
from scripts.admitted_count_source import ROOT, _load_epoch

EXPECTED = 'b752d072cd9e2c584bb95a784bf84a454bf54a34e9b030d88ef6b9ece39757ee'
CURRENT_FP = '246d35a19cf409a39b40564f551f970773575802c9868410c79d8621ab413789'


def load(modulus=32768):
    return _load_epoch(modulus, EXPECTED, CURRENT_FP,
        ROOT/'research_results/compact_campaign_20261001/round2338/admission.json',
        ROOT/'research_results/compact_campaign_20261001/round2336/polish.json')

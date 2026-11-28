import copy
import pytest
from scripts.arithmetic_lineage_refresh_source import (
    EXPECTED, PRIOR_EPOCH, CURRENT_FP, LEAF49_FP, LOW49_FP, validate_publication)


def receipt():
    return dict(status='independently_verified_arithmetic_lineage_gains_published', JSON_sha256=EXPECTED,
        old_JSON_sha256=PRIOR_EPOCH, unchanged_frontier_fingerprint=CURRENT_FP,
        records=[dict(modulus=49, candidate_fingerprint=LEAF49_FP,
                      retained_cap_frontier=[dict(fingerprint=LOW49_FP)])])


def test_new_epoch_preserves_its_predecessor_and_lower_Q_option():
    assert EXPECTED != PRIOR_EPOCH
    validate_publication(receipt())


@pytest.mark.parametrize('key', ['JSON_sha256', 'old_JSON_sha256', 'unchanged_frontier_fingerprint', 'status'])
def test_epoch_and_large_proof_mutations_fail_closed(key):
    r = copy.deepcopy(receipt()); r[key] = 'changed'
    with pytest.raises(ValueError): validate_publication(r)


def test_original_low_Q_fallback_cannot_disappear():
    r = receipt(); r['records'][0]['retained_cap_frontier'] = []
    with pytest.raises(ValueError): validate_publication(r)

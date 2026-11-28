import copy
import pytest
from scripts.refreshed_count_source import EXPECTED,ORIGIN_EPOCH,CURRENT_FP,validate_publication


def receipt():
    return dict(status='two_independently_verified_prime_polish_gains_published',JSON_sha256=EXPECTED,
        old_JSON_sha256=ORIGIN_EPOCH,unchanged_frontier_fingerprint=CURRENT_FP,
        records=[dict(modulus=43,candidate_fingerprint='8ac23aaa3bfefa90e8d361ce7c4a6430a4be786f255a0d7783c0a8f885c5b1f9'),
                 dict(modulus=47,candidate_fingerprint='f22ec7add298141e7cfa33eafef52d6f27a02a0a94e9365963900fbfce8d0e29')])


def test_separate_current_and_original_admission_epochs_are_explicitly_pinned():
    assert EXPECTED != ORIGIN_EPOCH
    validate_publication(receipt())


@pytest.mark.parametrize('key',['status','JSON_sha256','old_JSON_sha256','unchanged_frontier_fingerprint'])
def test_changed_catalog_or_large_source_cannot_hide_behind_a_prime_refresh(key):
    r = copy.deepcopy(receipt())
    r[key] = 'changed'
    with pytest.raises(ValueError):
        validate_publication(r)


def test_unreviewed_prime_material_is_not_an_admitted_source_epoch():
    r = receipt()
    r['records'][0]['candidate_fingerprint'] = 'changed'
    with pytest.raises(ValueError):
        validate_publication(r)

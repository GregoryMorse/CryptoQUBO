import copy
import pytest
from scripts.witness_orbit_refresh_source import EXPECTED,PRIOR_EPOCH,CURRENT_FP,PRIME_FPS,validate_publication


def receipt():
    return dict(status='independently_verified_witness_orbit_gains_published',JSON_sha256=EXPECTED,
        old_JSON_sha256=PRIOR_EPOCH,unchanged_frontier_fingerprint=CURRENT_FP,
        records=[dict(modulus=m,candidate_fingerprint=fp)for m,fp in PRIME_FPS.items()])


def test_any_refresh_uses_a_new_epoch_without_rewriting_ancestry():
    assert EXPECTED!=PRIOR_EPOCH
    validate_publication(receipt())


@pytest.mark.parametrize('key',['JSON_sha256','old_JSON_sha256','unchanged_frontier_fingerprint','status'])
def test_changed_epoch_or_large_frontier_fails_closed(key):
    p=copy.deepcopy(receipt());p[key]='changed'
    with pytest.raises(ValueError):validate_publication(p)


def test_prime_zero_chart_material_is_not_interchangeable_with_old_decoder_metadata():
    p=copy.deepcopy(receipt());p['records'][0]['candidate_fingerprint']='old_fixed_zero_chart'
    with pytest.raises(ValueError):validate_publication(p)

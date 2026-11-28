import copy
import pytest
from scripts.arithmetic_polish_refresh_source import (
    EXPECTED,PRIOR_EPOCH,CURRENT_FP,LEAF49_FP,LOW49_FP,validate_publication)


def receipt():
    return dict(status='independently_verified_arithmetic_lineage_gains_published',JSON_sha256=EXPECTED,
        old_JSON_sha256=PRIOR_EPOCH,unchanged_frontier_fingerprint=CURRENT_FP,
        records=[dict(modulus=49,candidate_fingerprint=LEAF49_FP,retained_cap_frontier=[dict(fingerprint=LOW49_FP)])])


def test_polish_is_a_new_epoch_not_a_rewritten_old_certificate():
    assert EXPECTED!=PRIOR_EPOCH
    validate_publication(receipt())


@pytest.mark.parametrize('key',['JSON_sha256','old_JSON_sha256','unchanged_frontier_fingerprint','status'])
def test_scope_or_epoch_mutation_is_rejected(key):
    r=copy.deepcopy(receipt());r[key]='changed'
    with pytest.raises(ValueError):validate_publication(r)


def test_more_variable_lower_coefficient_option_is_mandatory():
    r=receipt();r['records'][0]['retained_cap_frontier']=[]
    with pytest.raises(ValueError):validate_publication(r)

import copy
import pytest
from scripts.coordinate_refresh_source import (
    EXPECTED,INTERMEDIATE,PRIOR_EPOCH,CURRENT_FP,PRIME59_FP,validate_publications,
)


def receipts():
    main=dict(status='independently_verified_real_coordinate_gains_published',JSON_sha256=INTERMEDIATE,
        old_JSON_sha256=PRIOR_EPOCH,unchanged_frontier_fingerprint=CURRENT_FP,
        records=[dict(modulus=59,candidate_fingerprint=PRIME59_FP)])
    low=dict(status='independent_original_lowQ_option_preserved',old_JSON_sha256=INTERMEDIATE,
        JSON_sha256=EXPECTED,unchanged_primary59_fingerprint=PRIME59_FP,legacy_option_metrics=dict(maxQ=98))
    return main,low


def test_new_epoch_preserves_historical_and_dyadic_bindings():
    assert len({EXPECTED,INTERMEDIATE,PRIOR_EPOCH})==3
    validate_publications(*receipts())


@pytest.mark.parametrize('which,key',[(0,'JSON_sha256'),(0,'old_JSON_sha256'),
    (0,'unchanged_frontier_fingerprint'),(1,'JSON_sha256'),(1,'old_JSON_sha256'),
    (1,'unchanged_primary59_fingerprint')])
def test_changed_prime_or_dyadic_epoch_rejected(which,key):
    pair=copy.deepcopy(receipts());pair[which][key]='changed'
    with pytest.raises(ValueError):validate_publications(*pair)

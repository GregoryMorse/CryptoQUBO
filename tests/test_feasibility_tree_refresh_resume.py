import pytest
from scripts.refresh_verified_feasibility_tree import checkpoint_audit


def example():
    record=dict(status='sat',mode='product',modulus=9,target=1,auxiliary_bits=0,
                left_basis=[1,4,7],right_basis=[2,5,8],coefficients=[1,2,3])
    audit=dict(status='verified',minimum_energy=0,minimum_invalid_energy=1,
               covered_semantics=6,missing_semantics=0,all_zero_words=[1,2,3])
    data=dict(record,source_cache_sha256='current',exact_full_new_cube_audited=True,
              expected_raw_zero_words=[1,2,3],verification=audit)
    return record,data


def test_completed_audit_resume_uses_phi_for_prime_powers_not_n_minus_one():
    record,data=example()
    assert checkpoint_audit(data,record,'current')['covered_semantics']==6


def test_audit_resume_rejects_stale_coefficients_and_missing_semantics():
    record,data=example()
    for change in(dict(source_cache_sha256='old'),dict(coefficients=[3,2,1]),
                  dict(verification=dict(data['verification'],missing_semantics=1))):
        with pytest.raises(ValueError):checkpoint_audit(dict(data,**change),record,'current')

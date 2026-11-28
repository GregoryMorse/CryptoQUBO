import pytest
from scripts.polish_metric_incumbent_neighborhood import choose_incumbent


def data():
    return dict(catalog_sha256='snapshot',modulus=3,left_basis=[1,1],
                right_basis=[1,1],variables=4,auxiliary_bits=0,coefficients=[1,2,3])


def test_verified_incumbent_requires_the_exact_ancestor_and_decoder():
    original=data()
    candidate=dict(original,status='integer_prime_metric_HIT_REQUIRES_independent_replay',
                   metric_source_sha256='ancestor',coefficients=[2,1,1])
    assert choose_incumbent(original,'ancestor',candidate)==(2,1,1)
    for field,value in [('metric_source_sha256','other'),('catalog_sha256','other'),
                        ('right_basis',[1,2]),('modulus',5),('auxiliary_bits',1)]:
        with pytest.raises(ValueError):
            choose_incumbent(original,'ancestor',dict(candidate,**{field:value}))


def test_plain_source_is_unchanged_without_an_optional_incumbent():
    assert choose_incumbent(data(),'ancestor',None)==(1,2,3)

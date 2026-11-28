import pytest
from scripts.rebase_verified_metric_candidate import same_ports


def entry():return [2,2,[1,1],[1,2],[],[[0,0,0]],[1,2,3],[]]


def test_only_coefficients_and_zero_representatives_may_differ():
    a=entry();b=entry();b[5]=[[1,1,0]];b[6]=[3,2,1]
    same_ports(a,b)


@pytest.mark.parametrize('field,value',[(3,[1,1]),(7,[1]),(0,3)])
def test_rebase_cannot_hide_a_decoder_or_auxiliary_change(field,value):
    a=entry();b=entry();b[field]=value
    with pytest.raises(ValueError):same_ports(a,b)

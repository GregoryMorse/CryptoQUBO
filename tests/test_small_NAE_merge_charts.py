import pytest
from scripts.probe_small_NAE_merge_charts import canonical_chart,cube,integer_candidate,chart_key
from sat_qubo.ternary_unit_chart import free_signed_unit9_leaf
from sat_qubo.shared_inverse_leaf import residues


def free9_proposal():
    leaf=free_signed_unit9_leaf()
    return dict(modulus=9,proposed_variables=3,left_offset=leaf['left_offset'],right_offset=leaf['right_offset'],
        left_weights=leaf['left_weights'],right_weights=leaf['right_weights'],mapped_source_zero_words=list(range(8)))


def test_canonical_gauges_preserve_complete_unit_arithmetic():
    chart=canonical_chart(free9_proposal());bits,F,X,valid=cube(chart)
    assert valid.all()and len(chart_key(chart))==64
    leaf=integer_candidate(chart,(0,)*7)
    assert leaf['verification']['unit_pairs']==6 and len(leaf['verification']['all_zero_words'])==8
    assert {residues(leaf,b)for b in bits}=={(a,pow(a,-1,9))for a in range(9)if a%3}


def test_dense_width_guard_and_invalid_required_zero_are_not_silently_accepted():
    p=free9_proposal();p['proposed_variables']=20
    with pytest.raises(ValueError,match='dense'):canonical_chart(p)
    p=dict(modulus=5,proposed_variables=2,left_offset=0,right_offset=0,
        left_weights=[1,2],right_weights=[1,2],mapped_source_zero_words=[0])
    with pytest.raises(ValueError,match='invalid arithmetic'):canonical_chart(p)


@pytest.mark.parametrize('n',[14,15])
def test_small_port_orbit_control_is_still_small_and_exact(n):
    p=free9_proposal();p['proposed_variables']=n
    p['left_weights']=[*p['left_weights'],*([3]*(n-3))]
    p['right_weights']=[*p['right_weights'],*([6]*(n-3))]
    chart=canonical_chart(p);bits,F,X,valid=cube(chart)
    assert valid.all()and F.shape==(1<<n,n*(n+1)//2+1)and F.nbytes<=32*2**20
    leaf=integer_candidate(chart,(0,)*F.shape[1])
    assert leaf['verification']['unit_pairs']==6 and leaf['auxiliary_bits']==0

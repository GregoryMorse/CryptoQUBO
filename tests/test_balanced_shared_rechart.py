import numpy as np
import pytest
from scripts.search_balanced_shared_rechart import affine_parity_kernel, balanced_decoder, balanced_allowed_residues, rechart_domain
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, verify_shared_leaf


def test_balanced_identity_on_all_units_and_allowed_lifts():
    for r in range(3,10):
        modulus=1<<r
        for s in range(1,r//2+1):
            C=1<<s;D=modulus//C
            for y in range(1,modulus,2):
                x=pow(y,-1,modulus)
                for beta in range(C):
                    valid=((x-D*beta)*(y+D*beta))%modulus==1
                    assert valid == (beta*(x-y)%C==0)


def test_zero_rechart_keeps_complete_control():
    source=compile_shared_inverse_leaf(512)
    leaf=balanced_decoder(source,(0,)*(source['variables']+1),8)
    assert leaf['coefficients']==source['coefficients']
    assert leaf['auxiliary_bits']==0
    assert verify_shared_leaf(leaf)['unit_pairs']==256
    domain=rechart_domain(source,8)
    assert len(domain['words'])==256
    assert np.all(domain['required_beta_divisors']==1)


def test_rechart_exposes_cancelled_weights_as_true_auxiliaries():
    source=compile_shared_inverse_leaf(512)
    beta=[0]*(source['variables']+1)
    index=next(i for i,(a,b) in enumerate(zip(source['left_weights'],source['right_weights'])) if a==b==256)
    beta[index+1]=4
    leaf=balanced_decoder(source,tuple(beta),8)
    assert leaf['left_weights'][index]==leaf['right_weights'][index]==0
    assert leaf['auxiliary_bits']==1


def test_invalid_or_unproved_digit_range_rejected():
    source=compile_shared_inverse_leaf(512)
    with pytest.raises(ValueError):
        balanced_decoder(source,(0,)*13,256)
    with pytest.raises(ValueError):
        balanced_decoder(source,(0,)*12,8)


def test_general_roots_when_squared_digit_no_longer_vanishes():
    for r in range(4,10):
        m=1<<r
        y=np.arange(1,m,2,dtype=np.int64)
        x=np.asarray([pow(int(v),-1,m) for v in y])
        for s in range(1,r-1):
            C=1<<s;D=m//C
            period,roots=balanced_allowed_residues(x,y,D,C)
            for b in range(C):
                assert np.array_equal(((x-D*b)*(y+D*b))%m==1,roots[:,b%period])


def test_general_root_census_does_not_assume_linear_divisibility():
    source=compile_shared_inverse_leaf(1024)
    domain=rechart_domain(source,64)
    assert domain['required_beta_divisors'] is None
    assert domain['allowed_beta_period']<=64
    assert domain['allowed_beta_residues'][:,0].all()


def test_exact_affine_parity_kernel_includes_constant():
    assert affine_parity_kernel(list(range(8)),4)==(4,[])
    rank,kernel=affine_parity_kernel([0,3,4,7],4)
    assert rank==3 and kernel==[6]
    for word in (0,3,4,7):
        assert not ((1+2*word)&kernel[0]).bit_count()%2
    with pytest.raises(ValueError):affine_parity_kernel([-1],4)


def test_root_parity_descent_matches_existing_complete_chart():
    domain=rechart_domain(compile_shared_inverse_leaf(1024),64)
    assert domain['necessary_affine_parity_rank']==15
    assert domain['necessary_affine_parity_kernel']==[265]

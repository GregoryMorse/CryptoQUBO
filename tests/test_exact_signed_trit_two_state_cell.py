import numpy as np
import pytest
from scripts.probe_exact_signed_trit_two_state_cell import relation_table,verify_cell,verify_farkas,parity_obstruction


def test_two_state_product_census_has_exactly_1024_any_sections():
    B,F,valid,groups=relation_table()
    assert B.shape==(128,7)and F.shape==(128,29)
    assert len(groups)==18 and sum(len(g)==2 for g in groups)==10
    assert valid.sum()==28 and len({g[0]&31 for g in groups})==18
    for group in groups:
        for w in group:
            a,b,c,d,e,p,q=map(int,B[w])
            assert (2*a-1)*(c-b)*(d+e-1)==p-q


def test_zero_polynomial_is_not_a_two_state_product_certificate():
    with pytest.raises(ValueError):verify_cell((0,)*29)


def test_exact_dual_checker_requires_integer_rowwise_cancellation():
    F=np.array([[1],[1]],dtype=np.int64);thresholds=np.array([1,0])
    proof=dict(inequality_weights=[(0,1)],equality_weights=[(0,-1)],positive_rhs=1)
    assert verify_farkas(proof,F,thresholds,[1])
    assert not verify_farkas(dict(proof,positive_rhs=2),F,thresholds,[1])


def test_single_exact_parity_obstruction_covers_all_ANY_sections():
    proof=parity_obstruction()
    assert proof['covers_every_one_of_the_1024_sections']
    assert len(proof['required_zero_words'])==len(proof['forbidden_zero_words'])==8
    assert proof['exact_farkas']['positive_rhs']==8

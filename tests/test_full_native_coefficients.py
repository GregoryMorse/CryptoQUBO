import pytest
from fractions import Fraction
from scripts.audit_full_native_coefficients import design,verify_cap_trade,verify_basis_cap_trade


def test_independent_native_monomials_and_sparse_dual_sign_validation():
    assert design([0,1,2,4,7],3).tolist()==[[0,0,0,0,0,0,1],[1,0,0,0,0,0,1],
        [0,1,0,0,0,0,1],[0,0,1,0,0,0,1],[1,1,1,1,1,1,1]]
    with pytest.raises(ValueError):verify_cap_trade(2,[0],[1],2,{'weights':[[0,1]],'exact_right_hand_sum':-1})


def test_full_native_AND_cap_two_exact_contradiction():
    # h>=3 follows from three wrong AND rows and zero at111.
    # q_h<=2 then contradicts these moments,with no kernel parametrization.
    n=3;d=7;zeros=[0,1,2,7];wrong=[4,5,6,3]
    # -(E101+E011+E110)+E111+E100+E010 = -q_h.
    # Add q_h<=t and t<=2. RHS is -3+2=-1.
    weights=[[2,-1],[2*d+1,-1],[2*d+2,-1],[2*d+3,-1],
             [2*d+4,-1],[2*d+6,1],[2*d+7,1],[2*d+8,1]]
    assert verify_cap_trade(n,zeros,wrong,2,{'weights':weights,'exact_right_hand_sum':-1})


def test_complete_zero_basis_AND_contradiction_has_the_same_bound():
    B=[[0,0,1,-1,0,0,0],[0,0,1,0,-1,0,0],[0,0,1,0,0,-1,0]]
    proof={'weights':[[2,-1],[15,-1],[16,-1],[17,-1],[19,-1]],'exact_right_hand_sum':-1}
    assert verify_basis_cap_trade(B,3,[4,5,6,3],[],2,proof)


def test_native_integer_coefficients_need_not_have_integer_basis_coordinates():
    B=[[0,0,2,-2,0,0,0],[0,0,2,0,-2,0,0],[0,0,2,0,0,-2,0]]
    coordinates=[Fraction(-1,2),Fraction(1),Fraction(1)]
    native=[sum(coordinates[i]*B[i][j]for i in range(3))for j in range(7)]
    assert native==[0,0,3,1,-2,-2,0]
    assert all(v%2==0 for row in B for v in row)
    assert any(v%2 for v in native)

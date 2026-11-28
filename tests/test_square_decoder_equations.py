from itertools import product
import numpy as np
import pytest
from compiler.square_decoder_equations import (
    monomials, square_equations, evaluate_polynomials, screen,
    solve_linear, verify_contradiction,
)


def test_equations_are_exact_output_column_space_condition():
    G = np.asarray([[1,0], [1,1], [1,0], [1,1]], dtype=np.int64)
    z = np.asarray([0,0,1,1]); B = np.asarray([[1,0],[1,1],[1,1],[1,0]])
    E, H = square_equations(G,z,B,5)
    assert not np.any(H@B%5)
    for point in product(range(5),repeat=2):
        target=(z+G@np.asarray(point))**2%5
        assert bool(np.any(evaluate_polynomials(E,point,2,5))) == (solve_linear(B,target,5) is None)


def test_macaulay_exact_contradiction_and_corruption():
    # x=0 and x=1 cannot both hold.
    ms=monomials(1,2); E=np.zeros((2,len(ms)),dtype=np.int64)
    E[:,ms.index((1,))]=1; E[1,ms.index((0,))]=-1
    result=screen(E,1,5)
    assert result['status']=='exact_fixed_decoder_family_contradiction'
    assert verify_contradiction(result['certificate'])['status'].endswith('replayed')
    result['certificate']['row_multipliers']=[0]*len(result['certificate']['row_multipliers'])
    with pytest.raises(ValueError): verify_contradiction(result['certificate'])


def test_positive_square_auxiliary_absorption_control():
    # Old x=x1+x2, Y=x1 OR x2, z=x1 AND NOT x2 over F3.
    # The same zero set also encodes (x1+x2+z)^2=Y, all three x covered.
    bits=np.asarray([[w>>i&1 for i in range(4)]for w in (0,6,7,13)],dtype=np.int64)
    G=np.column_stack([np.ones(4,dtype=np.int64),bits[:,:2]])
    B=np.column_stack([np.ones(4,dtype=np.int64),bits[:,2]])
    E,_=square_equations(G,bits[:,3],B,3)
    result=screen(E,3,3)
    assert result['status']=='fixed_decoder_equations_exhausted'
    assert [0,1,1] in result['candidates']
    assert set(map(int,(G@np.asarray([0,1,1])+bits[:,3])%3))==set(range(3))
    q=[2,1,1,1,0,-2,-2,-2,2,0,0]
    zeros=[]
    for word in range(16):
        x=[word>>i&1 for i in range(4)]
        energy=sum(a*b for a,b in zip(q[:4],x))+q[-1]
        energy+=sum(q[4+at]*x[i]*x[j]for at,(i,j)in enumerate(__import__('itertools').combinations(range(4),2)))
        assert energy>=0
        if energy==0: zeros.append(word)
    assert zeros==[0,6,7,13]


def test_nonzero_weight_product_certificate_is_scoped_and_exact():
    ms=monomials(2,2); E=np.zeros((1,len(ms)),dtype=np.int64)
    E[0,ms.index((1,1))]=1
    assert screen(E,2,5)['status']!='exact_fixed_decoder_family_contradiction'
    result=screen(E,2,5,required_nonzero_axes=[0,1])
    assert result['status']=='exact_fixed_decoder_family_contradiction'
    assert all(v>0 for v in verify_contradiction(result['certificate'])['target_monomial'])
    result['certificate']['required_nonzero_axes']=[0]
    with pytest.raises(ValueError): verify_contradiction(result['certificate'])


def test_incomplete_linearization_is_not_called_unsat():
    E=np.zeros((0,len(monomials(4,2))),dtype=np.int64)
    result=screen(E,4,29,enumeration_limit=10)
    assert result['status']=='unresolved_NOT_infeasibility'
    assert result['finite_field_candidate_space']==29**4


def test_field_and_matrix_guards():
    with pytest.raises(ValueError): square_equations([[1]],[0],[[1]],9)
    with pytest.raises(ValueError): square_equations([[1]],[0,1],[[1]],5)

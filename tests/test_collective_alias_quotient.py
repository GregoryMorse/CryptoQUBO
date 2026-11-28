import numpy as np
import pytest
from scripts.analyze_collective_alias_quotient import primitive_key,exact_row_quotient
from scripts.verify_collective_alias_quotient import verify_quotient,determinant_mod


def test_exact_projective_zero_equivalence_is_not_equal_energy():
    result=exact_row_quotient([[1,0,1]],[[2,1,2],[4,2,4],[3,0,3],[2,-1,2]])
    q=result['quotients']
    assert q[0]!=q[1] and primitive_key(q[0])==primitive_key(q[1])==primitive_key(q[3])
    assert not any(q[2]) and result['exact_rank']==1
    B=np.asarray(result['integer_reduced_rows']);K=np.asarray([[1,0,1]])
    assert np.array_equal(K[:,result['pivot_columns']]@B,result['denominator']*K)


def test_quotient_keeps_rational_denominators_and_validates_input_bounds():
    result=exact_row_quotient([[2,1,0]],[[1,0,0],[2,0,0]])
    assert result['denominator']==2 and primitive_key(result['quotients'][0])==primitive_key(result['quotients'][1])
    with pytest.raises(ValueError):exact_row_quotient([[1,2]],[[1,2,3]])
    with pytest.raises(ValueError):exact_row_quotient([[17,0]],[[1,2]])


def test_independent_integer_replay_rejects_wrong_basis_or_quotient():
    from copy import deepcopy
    K=[[2,1,0]];F=[[1,0,0],[2,0,0]];proof=exact_row_quotient(K,F)
    rows,det=verify_quotient(K,F,proof)
    assert rows==proof['quotients'] and det and determinant_mod([[1,2],[2,4]])==0
    bad=deepcopy(proof);bad['integer_reduced_rows'][0][1]+=1
    with pytest.raises(ValueError,match='reconstruct'):verify_quotient(K,F,bad)
    bad=deepcopy(proof);bad['quotients'][0][0]+=1
    with pytest.raises(ValueError,match='target quotient'):verify_quotient(K,F,bad)

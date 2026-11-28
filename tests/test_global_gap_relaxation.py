from itertools import product
import numpy as np
from scripts.prove_global_gap_quadratic_relaxation import build,verify_dual
from scripts.profile_conditional_parent_ratio import evaluate
import pytest


def test_every_relaxation_premise_is_valid_on_the_actual_boolean_cube():
    P=(1,1,0,-2,0,0,0);Q=(-3,3,1,0,0,0,0)
    A,rhs,_,_=build(P,Q,3,roots=[[1,-1,1,0]])
    for bits in product((0,1),repeat=3):
        word=sum(v<<j for j,v in enumerate(bits));lift=np.asarray([*bits,bits[0]*bits[1],bits[0]*bits[2],bits[1]*bits[2]])
        assert np.all((A@lift)[2:]>=rhs[2:])
        assert bool(np.all(A@lift>=rhs))==(evaluate(P,word,3)>=1 and evaluate(Q,word,3)<=0)


def test_dual_validator_rejects_a_false_unconditional_premise():
    data=dict(parent_coefficients=[1,0],coefficients=[1,0],core_variables=1,
              exact_dual_premises=[dict(coefficients=[[0,1]],rhs=1,weight=-1,tag=dict(kind='small_support'))])
    with pytest.raises(ValueError):verify_dual(data)

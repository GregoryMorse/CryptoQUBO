import numpy as np
from compiler.mean_copy_qubo import compile_mean_copies
from scripts.search_mean_copy_unit_template import template_matrix,multiplicities


def test_template_parameters_compile_back_to_declared_fields_and_couplings():
    m=[1,2,3];T,even=template_matrix(m);theta=np.asarray([1,2,1,-1,2,-2,1],dtype=np.int64)
    q,proof=compile_mean_copies(tuple(map(int,T@theta)),m)
    assert max(map(abs,q))<=2 and even==[1]and proof['variables']==6


def test_extra_digit_patterns_are_complete_and_unique():
    patterns=list(multiplicities(3,2))
    assert len(patterns)==6 and len({tuple(v)for v in patterns})==6
    assert all(sum(v)==5 for v in patterns)


def test_asymmetric_weighted_template_uses_sum_weights_not_copy_count():
    from compiler.mean_copy_qubo import compile_weighted_mean_copies
    m=[2,1];parts=[[1,2],[1]];T,even=template_matrix(m,parts)
    base=tuple(map(int,T@np.asarray([1,1,-1],dtype=np.int64)))
    assert base==(3,1,-3,0)and not even
    compiled,_=compile_weighted_mean_copies(base,parts)
    assert compiled==(1,2,1,0,-1,-2,0)

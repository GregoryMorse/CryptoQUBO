import itertools
import numpy as np
import pytest
from scripts.search_retained_state_count_reuse import extend_unimodular_minor,verify_reuse


def example():
    A=np.asarray([[1,*bits]for bits in itertools.product((0,1),repeat=3)],dtype=np.int64)
    minor=[0,4,2,1];N=np.asarray([[1,0,0,0],[-1,1,0,0],[-1,0,1,0],[-1,0,0,1]],dtype=np.int64)
    return A,N,minor


def test_extend_integer_minor_counts_retained_nonlinear_coordinate_exactly():
    A,N,minor=example();u=A[:,1]*A[:,2];B,M,H,rows=extend_unimodular_minor(A,N,minor,u)
    assert np.array_equal(M@B[rows],np.eye(5,dtype=np.int64))
    form=np.asarray([1,-1,2,-1,3]);assert np.array_equal(M@(B@form)[rows],form)
    assert extend_unimodular_minor(A,N,minor,A[:,1])is None


def test_general_count_reuse_expands_one_shared_intermediate_only_once():
    A,N,minor=example();forms=np.asarray([[0,1,1,0]]*5);carry=(A@forms[0])//2
    audit=verify_reuse(A,N,minor,carry,forms,list(range(5)),0,[1,2,3],[0,0,0,0,2])
    assert audit['outputs']==3
    assert audit['integer_equation_terms'][-1]['output_terms']==[(0,2),(2,-2)]
    with pytest.raises(ValueError):verify_reuse(A,N,minor,carry,forms,list(range(5)),0,[0,1,2],[0,0,0,0,2])

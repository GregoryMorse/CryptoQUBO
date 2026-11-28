import numpy as np
import sympy as sp
import pytest
from scripts.recondition_leaf_integer_lattice import (
    verify_embedding_integer_kernel,embedding_integer_kernel_basis,integral_sublattice_index)


def data():
    a=np.asarray([[2,1,1]])
    u=sp.Matrix([[-1,1,1],[0,-1,1],[0,1,0]])
    b=u.row_join(32*u*sp.Matrix(a.tolist()).T)
    return a,u,b


def test_unimodular_zero_tail_rows_prove_a_complete_integer_kernel():
    a,u,b=data()
    kernel,proof=verify_embedding_integer_kernel(a,b,u,32)
    assert kernel==u[:2,:] and proof['full_integer_kernel_proved']
    assert proof['rank']==1 and abs(proof['transformation_determinant'])==1


def test_a_proper_sublattice_passes_annihilation_but_not_saturation():
    a,u,b=data();u[0,:]=2*u[0,:];b[0,:]=2*b[0,:]
    assert sp.Matrix(a)*u[:2,:].T==sp.zeros(1,2)
    with pytest.raises(ValueError,match='not unimodular'):
        verify_embedding_integer_kernel(a,b,u,32)


def test_matching_dimensions_alone_cannot_hide_a_wrong_transform():
    a,u,b=data();b[0,0]+=1
    with pytest.raises(ValueError,match='claimed integer transformation'):
        verify_embedding_integer_kernel(a,b,u,32)


def test_an_unfinished_embedding_is_not_called_a_complete_kernel():
    a,_,_=data();u=sp.eye(3);b=u.row_join(32*u*sp.Matrix(a.tolist()).T)
    kernel,proof=verify_embedding_integer_kernel(a,b,u,32)
    assert kernel is None and proof['zero_rows']==0 and proof['required_zero_rows']==2


def test_native_lll_embedding_preserves_saturation():
    pytest.importorskip('fpylll')
    a=np.asarray([[2,1,1],[2,1,1]])
    kernel,proof=embedding_integer_kernel_basis(a)
    assert kernel.shape==(2,3) and sp.Matrix(a)*kernel.T==sp.zeros(2,2)
    assert proof['attempts'][-1]['full_integer_kernel_proved']


def test_gram_index_distinguishes_a_proper_sublattice_from_a_basis_change():
    _a,u,_b=data();full=u[:2,:];sub=full.copy();sub[0,:]=2*sub[0,:]
    assert integral_sublattice_index(full,sub)==2
    assert integral_sublattice_index(full,sp.Matrix([[1,1],[0,1]])*full)==1
    with pytest.raises(ValueError,match='same rational space'):
        integral_sublattice_index(full,sp.Matrix([[1,0,0],[0,1,0]]))


def test_fractional_equations_are_not_silently_truncated():
    _a,u,b=data()
    with pytest.raises(ValueError,match='exact integer'):
        verify_embedding_integer_kernel(np.asarray([[2,1,.5]]),b,u,32)


def test_equal_covolumes_and_rational_spans_do_not_prove_containment():
    # These have index-ratio one but neither is contained in the other.
    with pytest.raises(ValueError,match='not integrally contained'):
        integral_sublattice_index(sp.diag(2,1),sp.diag(1,2))

import itertools
import numpy as np
import sympy as sp


def test_GF2_phase_equivalence_need_not_preserve_reusable_real_affine_span():
    cube=np.asarray(list(itertools.product((0,1),repeat=3)),dtype=np.int64);x,y,z=cube.T
    phase=x*(y^z);A=np.column_stack([np.ones(8,dtype=np.int64),cube,phase]);u=x*y;v=x*z
    assert np.array_equal(u^v,phase)
    assert np.array_equal((x+y)//2,u)and np.array_equal((x+z)//2,v)
    assert sp.Matrix(np.column_stack([A,u])).rank()==6
    assert sp.Matrix(np.column_stack([A,v])).rank()==6
    assert sp.Matrix(np.column_stack([A,u,v])).rank()==7

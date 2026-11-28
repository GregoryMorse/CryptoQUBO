import itertools
import numpy as np
from scripts.build_full_retained_fanout_bank import full_function_space
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column


def test_two_cubic_outputs_can_cancel_to_quadratic_and_are_not_filtered_out():
    A=np.asarray([[1,*bits]for bits in itertools.product((0,1),repeat=3)],dtype=np.int64)
    x,y,z=A[:,1],A[:,2],A[:,3];u=x*y
    first=(u*x)^(u*z)^(x*z);second=u*z
    affine,_,products,full=full_function_space(A,u[:,None]);quad=BinarySpan(products)
    a=affine.reduce(bit_column(first))[0];b=affine.reduce(bit_column(second))[0]
    assert quad.reduce(a)[0]!=0 and quad.reduce(b)[0]!=0
    assert quad.reduce(a^b)[0]==0
    assert full.reduce(a)[0]==0 and full.reduce(b)[0]==0
    pivots=sorted(full.basis)
    project=lambda value:sum((value>>p&1)<<i for i,p in enumerate(pivots))
    assert project(a)^project(b)==project(a^b)
    assert len(BinarySpan(project(v[0])for v in full.basis.values()).basis)==len(full.basis)


def test_all_literal_polarities_reduce_to_the_two_exported_classes():
    A=np.asarray([[1,*bits]for bits in itertools.product((0,1),repeat=4)],dtype=np.int64)
    x,y,a,b=A[:,1:].T;u=x*y
    affine=BinarySpan(bit_column(A[:,j])for j in range(A.shape[1]))
    base=(u*a)^(u*b)^(a*b)
    for flip_u,flip_a,flip_b in itertools.product((0,1),repeat=3):
        g=u^flip_u;s=a^flip_a;t=b^flip_b;value=(g*s)^(g*t)^(s*t)
        assert any(affine.reduce(bit_column(value^base^(u*phase)))[0]==0 for phase in(0,1))

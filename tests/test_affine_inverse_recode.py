from itertools import product

import numpy as np
import pytest

from compiler.affine_inverse_recode import construct,verify
from compiler.power_two_module import PowerTwoModule,encode
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf


def test_large_digit_module_interpolates_nonunit_columns_exactly():
    G=PowerTwoModule(6);A=np.asarray([[1,2,4],[0,2,6]])
    for col in A:G.insert(encode(col,6))
    exact={tuple(v@A%64) for v in np.asarray(list(product(range(64),repeat=2)))}
    assert 2**sum(G.ranks())==len(exact)
    for x in ((1,2,4),(1,3,4),(33,0,7),(61,34,0),(55,12,0),*list(exact)[:40]):
        r,w=G.solve(encode(np.asarray(x),6));assert (not any(r))==(x in exact)
        if w is not None:
            k=np.asarray([sum((q>>i&1)<<j for j,q in enumerate(w)) for i in (0,1)])
            assert tuple(k@A%64)==x


def test_same_energy_recode_changes_inverse_labels_but_not_zero_words():
    p=compile_shared_inverse_leaf(16);m=p['modulus']
    # Reciprocal of a unit -x is -1/x.
    f=lambda side:[-k%m for k in (p[side+'_offset'],*p[side+'_weights'])]
    q=construct(p,f('left'),f('right'));a=verify(q)
    assert q['coefficients']==list(p['coefficients'])
    assert a['all_zero_words']==verify_shared_leaf(q)['all_zero_words']==verify_shared_leaf(p)['all_zero_words']
    assert q['left_offset']!=p['left_offset']
    q['affine_port_lift']['right'][0]^=1
    with pytest.raises(ValueError):verify(q)


def test_newton_shear_constructs_all_parameters_without_modular_division():
    from compiler.bounded_next_carry_profile import certified_chart
    from scripts.compile_inverse_shear_family import derive,evaluate,instantiate
    from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
    m=32;step=16;p=compile_shared_inverse_leaf(m);C=dict(certified_chart(p),modulus=m)
    B,L,R=(C[k] for k in ('B','L','R'));A=np.column_stack((np.ones(len(B),dtype=np.int64),B))
    fam=derive(C,step);assert fam['complete_family'] and fam['degree_cap']==1
    fam['parent_fingerprint']=inverse_leaf_fingerprint(p)
    for k in (0,1,2,5,11,63,1021):
        r=A@evaluate(fam['right_newton_coefficients'],k,m);u=(L+k*step*R)%m
        assert len(set(u))==len(u) and np.all((u*r-1)%m==0)
        assert verify(instantiate(p,fam,k))['unit_pairs']==m//2

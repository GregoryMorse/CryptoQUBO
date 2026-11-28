from itertools import product
from random import Random

import numpy as np

from compiler.two_bit_tangent_module import Mod4Basis,ZERO,add4,neg4,planes
from scripts.probe_two_bit_tangent_module import dual_module,scalar
from scripts.probe_two_bit_reuse import sign_join


def test_mod4_reduces_exactly_and_replays_dual_obstructions():
    random=Random(2694)
    for count in (0,1,2,3,4):
        G=np.asarray([[random.randrange(4) for _ in range(3)] for _ in range(count)],dtype=np.int64).reshape(count,3)
        truth={tuple(x) for x in (np.asarray(list(product(range(4),repeat=count)))@G%4)}
        basis=Mod4Basis()
        cols=[planes(g) for g in G]
        for c in cols:basis.insert(c)
        quotient,_=basis.quotient()
        for vector in product(range(4),repeat=3):
            v=planes(np.asarray(vector)); residual,w=basis.solve(v)
            assert (residual==ZERO)==(vector in truth)
            if w is not None:
                digits=[(w[0]>>i&1)+2*(w[1]>>i&1) for i in range(count)]
                assert tuple(np.asarray(digits)@G%4)==vector
            else:
                dual=dual_module(basis,v,residual)
                assert scalar(dual,v)!=0 and all(scalar(dual,c)==0 for c in cols)
            for c in cols:assert quotient(v)==quotient(add4(v,c))==quotient(add4(v,neg4(c)))


def test_opposite_signed_block_preserves_every_inverse_pair():
    for m in (8,16,32,128):
        seen=set()
        for x in range(1,m,2):
            y=pow(x,-1,m); fix=(-x*((x*y-1)//m))%4
            for t in range(4):
                u=(x+m*t)%(4*m);v=(y+m*(fix-t))%(4*m)
                assert (u*v)%(4*m)==1
                seen.add((u,v))
        assert seen=={(u,pow(u,-1,4*m)) for u in range(1,4*m,2)}


def test_two_bit_compiler_replays_against_the_native_cube():
    import pytest
    from compiler.bounded_next_carry_profile import certified_chart
    from compiler.two_bit_tangent_lift import construct,verify
    from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf
    from itertools import combinations
    m=8
    p=compile_shared_inverse_leaf(m);C=certified_chart(p);B,L,R=C['B'],C['L'],C['R'];n=p['variables']
    S=Mod4Basis();labels=[]
    for j,v in enumerate([np.ones(len(B),dtype=np.int64),*B.T]):
        S.insert(planes(v));labels.append(('phase',j))
    for a,b in combinations(range(n),2):
        S.insert(planes(B[:,a]&B[:,b]));labels.append(('cell',a,b))
    residual,w=S.solve(planes(-L*((L*R-1)//m)%4));assert residual==ZERO
    phase=[0]*(n+1);cells=[]
    for j,(tag,*axis) in enumerate(labels):
        k=(w[0]>>j&1)+2*(w[1]>>j&1)
        if not k:continue
        if tag=='phase':phase[axis[0]]=k
        else:cells.append(dict(axes=axis,mask=0,offset=0,weight=k))
    q=construct(p,dict(phase=phase,cells=cells,translations=[]))
    proof=verify(q); brute=verify_shared_leaf(q)
    assert proof['all_zero_words']==brute['all_zero_words'] and proof['unit_pairs']==16
    q['left_offset']^=1
    with pytest.raises(ValueError,match='offset or decoder changed'):verify(q)


def test_sign_join_keeps_one_orientation_per_cell_and_replays():
    import functools,operator
    options=[[1,2],[3,19],[6,7],[9,12],[2,13]]
    find,_=sign_join(options)
    want={functools.reduce(operator.xor,t,0) for t in product(*options)}
    for v in range(32):
        q=find(v)
        assert (q is not None)==(v in want)
        if q is not None:assert functools.reduce(operator.xor,(p[i] for p,i in zip(options,q)),0)==v

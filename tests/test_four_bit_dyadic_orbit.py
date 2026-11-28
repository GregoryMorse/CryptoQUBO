from itertools import product

import numpy as np

from scripts.probe_four_bit_dyadic_orbit import affine_chi,orbit_fix,verify_orbit,xor_chi
from compiler.four_bit_tangent_module import Mod16Basis,ZERO16,add16,controlled_xor_orbit_qubo,neg16,planes16
from compiler.three_bit_tangent_module import tangent_word


def test_four_bit_orbit_derivative_matches_every_odd_residue():
    x=np.arange(1,16,2)
    chi=orbit_fix(x)
    assert [pow(int(a),-2,16) for a in x]==list(1+8*chi)
    for m in (16,32,64,128):
        x=np.arange(1,m,2)
        y=np.asarray([pow(int(a),-1,m) for a in x])
        _,_,r=verify_orbit(m,x,y)
        assert r['verified_pairs']==8*m and r['uncorrected_signed_orbit_failures']==2*m


def test_chi_can_reuse_an_existing_and_for_a_one_state_orbit():
    B=np.asarray([(a,b,a&b) for a,b in product((0,1),repeat=2)])
    t=B[:,0]^B[:,1]
    d,kind=affine_chi(B,t)
    assert kind=='xor_with_existing_product'
    assert np.array_equal(d['offset']+sum(k*B[:,j] for j,k in d['terms']),t)


def test_four_bit_ring_membership_coefficient_witness_and_fringe():
    G=Mod16Basis();A=np.asarray([[2,6,8],[7,14,13],[8,0,4]])
    for x in A:G.insert(planes16(x))
    exact={tuple(w@A%16) for w in np.asarray(list(product(range(16),repeat=3)))}
    red=G.quotient()
    for x in product(range(16),repeat=3):
        v=planes16(np.asarray(x));r,w=G.solve(v)
        assert add16(neg16(v),v)==ZERO16
        assert (r==ZERO16)==(red(v)==ZERO16)==(x in exact)
        if w is not None:
            u=np.asarray([sum((k>>i&1)<<j for j,k in enumerate(w)) for i in range(3)])
            assert tuple(u@A%16)==x
    m=128;L=np.arange(1,m,2);R=np.asarray([pow(int(x),-1,m) for x in L]);B=(L[:,None]>>np.arange(7))&1
    tangent_word(dict(modulus=m,L=L,R=R,B=B),32,bits=4)
    assert xor_chi(B,orbit_fix(L))==dict(axes=(1,2),complement=False)


def test_uniform_controlled_xor_orbit_costs_two_states_and_has_integer_gap():
    from compiler.zero_chart_dyadic_lift import energy
    for s in (False,True):
        q=controlled_xor_orbit_qubo(complement=s)
        assert max(map(abs,q))<=6
        for row in product((0,1),repeat=5):
            a,b,t,p,z=row;word=sum(v<<j for j,v in enumerate(row));val=energy(q,5,word)
            good=p==a*b and z==t*(a^b^int(s))
            assert val==0 if good else val>=1

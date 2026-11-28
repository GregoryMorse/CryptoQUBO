from itertools import product

import numpy as np
import pytest

from compiler.current_care_technology import pack
from compiler.five_bit_tangent_module import Mod32Basis,add32,neg32,planes32
from scripts.probe_frozen_joint_count import (
    BinarySpan,least_sum_four,monomial_filtration,odd_support_master,six_counter_columns,
    small_translation_columns,
)


def test_distinct_word_filtration_preserves_the_first_degree_of_each_monomial():
    rows = np.array(list(product((0,1),repeat=5)),dtype=np.int64)
    cols = tuple(map(pack,rows.T))
    p = list(monomial_filtration(cols,len(rows),5))
    assert list(map(len,p)) == [1,5,10,10,5,1]
    assert p[-1] == {1<<31}


def test_ring_join_deliberately_allows_lower_weights_but_needs_four_supports():
    module = Mod32Basis()
    target = (0,0,0,0,0b1111)
    result = least_sum_four(module,target,(1,2,4,8),1)
    assert result['minimum_through_four']==4
    assert result['weights_examined']==60
    assert least_sum_four(module,target,(1,2,4),2)['minimum_through_four'] is None


def test_phased_half_count_and_binary_counter_newton_degrees_are_exact():
    rows = np.array(list(product((0,1),repeat=5)),dtype=np.int64)
    for offset in (0,1,2):
        s = rows.sum(axis=1)+offset
        # The coefficient of the full product is its fifth difference.
        sign = (-1)**(5-rows.sum(axis=1))
        d1 = int(sign@(s>>1&1))
        d2 = int(sign@(s>>2&1))
        assert d1%2==d2%2==0
        if offset==0:
            assert (d1,d2)==(0,-4)


def test_six_axis_signed_output_formula_and_root_squeeze():
    rows = np.array(list(product((0,1),repeat=6)),dtype=np.int64)
    columns = tuple(map(pack,rows.T))
    lower = Mod32Basis()
    for words in monomial_filtration(columns,len(rows),4):
        for w in words:
            lower.insert((w,0,0,0,0))
    p6 = planes32(rows.prod(axis=1))
    p5 = np.array([np.delete(rows,j,axis=1).prod(axis=1) for j in range(6)])
    for signs in product((0,1),repeat=6):
        L,H = six_counter_columns(p6,planes32(p5.sum(axis=0)),planes32(np.array(signs)@p5))
        n = (rows^signs).sum(axis=1)
        expected = (n>>1&1,n>>2)
        for col,res in zip((L,H),expected):
            if sum(signs)%2:
                col = neg32(col)
            assert lower.solve(add32(planes32(res),neg32(col)))[1] is not None
        for u,v in product((0,1),repeat=2):
            b = n-2*u-4*v
            penalty = b*(b-1)//2
            assert np.all(penalty>=0)
            assert np.array_equal(penalty==0,(expected[0]==u)&(expected[1]==v))


def test_sqrt_scale_relaxation_replays_nonlinear_terms_in_even_cubic_module():
    bits = np.array(list(product((0,1),repeat=3)),dtype=np.int64)
    x = 1+16*bits[:,0]+32*bits[:,1]+64*bits[:,2]
    y = np.array([pow(int(v),-1,65536) for v in x],dtype=np.int64)
    inv = np.array([pow(int(v),-1,32) for v in x],dtype=np.int64)
    a = np.c_[np.ones(len(bits),dtype=np.int64),bits]
    p = Mod32Basis()
    for j,monomials in enumerate(monomial_filtration(tuple(map(pack,bits.T)),len(bits),3)):
        for mon in monomials:
            p.insert((0,mon,0,0,0) if j==3 else (mon,0,0,0,0))
    assert len(small_translation_columns(64,a,x,y,inv,p))==8


def test_odd_support_sat_matches_all_direct_affine_second_bits():
    pytest.importorskip('pycryptosat')
    pytest.importorskip('pysat')
    cube = np.array(list(product((0,1),repeat=3)),dtype=np.int64)
    a,b,c = cube.T
    chart = np.c_[a,b,c,a,b^c,a&b]
    span = BinarySpan(((1<<len(chart))-1,*map(pack,chart.T)))
    f,_,_,_ = odd_support_master(chart,3)
    for mask in product((0,1),repeat=chart.shape[1]):
        observed = span.reduce(pack(((chart@mask)>>1)&1))[0]==0
        sat,_ = f.solve([(i+1) if x else -(i+1) for i,x in enumerate(mask)])
        assert sat == (sum(mask)>=3 and observed)

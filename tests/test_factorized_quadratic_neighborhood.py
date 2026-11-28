from itertools import combinations,product
import numpy as np
from compiler.factorized_quadratic_neighborhood import gradient_map,pair_batch,coordinate_bounds


def energy(q,w,n):
    bits=[w>>i&1 for i in range(n)]
    return q[-1]+sum(q[i]*bits[i]for i in range(n))+sum(v*bits[i]*bits[j]for(i,j),v in zip(combinations(range(n),2),q[n:-1]))


def test_factored_single_and_pair_rows_equal_direct_integer_differences():
    n=4;zeros=list(range(16));rng=np.random.default_rng(3)
    A,_=gradient_map(zeros,n)
    for _ in range(6):
        q=rng.integers(-3,4,n*(n+1)//2+1);g=A@q;u=np.r_[q,g]
        for z in zeros:
            for i in range(n):assert g[z*n+i]==energy(q,z^(1<<i),n)-energy(q,z,n)
        for start,stop in((0,2),(2,6)):
            C,rhs,words=pair_batch(zeros,n,start,stop)
            got=C@u
            expected=[energy(q,z^(1<<i)^(1<<j),n)-energy(q,z,n)for i,j in list(combinations(range(n),2))[start:stop]for z in zeros]
            assert got.tolist()==expected and not np.any(rhs)
            assert C.nnz==3*len(expected)


def test_all_AND_neighbor_constraints_accept_exact_known_penalty():
    zeros=[0,1,2,7];q=np.asarray([0,0,3,1,-2,-2,0]);A,single_rhs=gradient_map(zeros,3);g=A@q
    C,pair_rhs,words=pair_batch(zeros,3,0,3)
    assert np.all(g>=single_rhs)and np.all(C@np.r_[q,g]>=pair_rhs)
    assert pair_rhs.tolist()==[int(w not in zeros)for w in words]


def test_exact_coordinate_bounds_cover_every_capped_integral_free_vector():
    H=np.asarray([[2,1],[0,1]],dtype=np.int64);U=np.asarray([[8,-8],[0,16]],dtype=np.int64)
    bounds=coordinate_bounds(U,3)
    assert bounds.tolist()==[1,4]
    for q in product(range(-3,4),repeat=2):
        raw=np.asarray(q)@U
        if np.any(raw%16):continue
        z=raw//16
        assert np.array_equal(z@H,q)and np.all(np.abs(z)<=bounds)

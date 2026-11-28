import math
from itertools import product
import numpy as np
import pytest
from compiler.unit_power_charts import prime_power,powers,minor,fit,labels,project
from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system,solve_prime_modular_linear_system
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def test_power_orbits_really_permute_units_and_negative_exponent_only_swaps_inverse_ports():
    for m in(2,4,8,16,23,27,64,81,128,243):
        _p,_a,order=prime_power(m);units=[a for a in range(m)if math.gcd(a,m)==1]
        for u in powers(m):
            assert sorted(pow(a,u,m)for a in units)==units
            for a in units:
                b=pow(a,-1,m)
                assert pow(a,u,m)*pow(b,u,m)%m==1
                assert pow(a,-u,m)==pow(b,u,m)
        assert len(powers(m))*2==sum(math.gcd(u,order)==1 for u in range(1,order))or order<=2
    with pytest.raises(ValueError):prime_power(15)


def test_batched_unit_minor_readouts_match_independent_field_and_Howell_solvers():
    B=np.asarray(list(product((0,1),repeat=3)),dtype=np.int64);A=np.column_stack((np.ones(8,dtype=np.int64),B))
    rng=np.random.default_rng(2552)
    for m in(4,8,16,5,7):
        T=rng.integers(0,m,size=(8,10));T[:,:3]=A@rng.integers(0,m,size=(4,3))%m
        good,C=fit(minor(A,m),T)
        solver=solve_power_of_two_modular_linear_system if m&(m-1)==0 else solve_prime_modular_linear_system
        expected=[solver(A.tolist(),T[:,j].tolist(),m)is not None for j in range(10)]
        assert good.tolist()==expected
        assert np.all((A@C[:,good]-T[:,good])%m==0)


def test_odd_prime_power_minor_is_valid_over_the_ring_not_just_the_residue_field():
    A=np.asarray([[1,0],[1,1],[1,2]],dtype=np.int64);T=np.asarray([[2,1],[5,1],[8,4]],dtype=np.int64)
    good,C=fit(minor(A,9),T)
    assert good.tolist()==[True,False]and C[:,0].tolist()==[2,3]
    with pytest.raises(ValueError,match='torsion'):minor(np.asarray([[1,0],[1,3]]),9)


def test_known_small_chart_has_complete_power_labels_and_information_loss_is_not_rescued():
    parent=compile_shared_inverse_leaf(64);words=parent['verification']['all_zero_words']
    values=labels(parent,words,powers(64))
    assert values.shape==(32,len(powers(64)),2)
    assert np.all(values[:,:,0]*values[:,:,1]%64==1)
    assert project(parent,[0])['status']=='unit_bijection_cannot_recover_projected_label_collision'

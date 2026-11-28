from itertools import product
import numpy as np
import pytest
from compiler.fiber_response_geometry import affine_local_energy_difference,strict_integer_response_classifier
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector


def energy(q,bits):
    c,L,Q=_zero_auxiliary_terms(q,len(bits))
    return c+sum(v*b for v,b in zip(L,bits))+sum(v*bits[i]*bits[j]for(i,j),v in Q.items())


def test_response_identity_and_strict_tie_break_hold_on_every_context():
    rng=np.random.default_rng(20261028);n=6;axes=(1,3,5)
    for _ in range(30):
        q=list(map(int,rng.integers(-2,3,size=1+n+n*(n-1)//2)))
        for first,second in(((0,0,1),(1,1,0)),((0,1,0),(1,0,1)),((0,0,0),(0,0,1))):
            rule=strict_integer_response_classifier(q,n,axes,first,second)
            assert rule['maximum_abs_weight_bound']<=12 and rule['maximum_abs_intercept_bound']<=25
            for context in product((0,1),repeat=3):
                low=[0]*n;high=[0]*n
                for axis,value in zip(rule['context_axes'],context):low[axis]=high[axis]=value
                for axis,a,b in zip(axes,first,second):low[axis]=a;high[axis]=b
                delta=energy(q,high)-energy(q,low)
                assert delta==rule['difference_constant']+sum(a*b for a,b in zip(rule['difference_weights'],context))
                score=rule['score_constant']+sum(a*b for a,b in zip(rule['score_weights'],context))
                assert score!=0 and (score<0)==(delta<0)


def test_betweenness_cell_steers_duplicate_digit_without_an_extra_variable():
    # Q=(b-c)(b-d), with local(a,b,c), existing contextd.
    q=tuple(map(int,_zero_auxiliary_vector(0,[0,1,0,0],{(1,2):-1,(1,3):-1,(2,3):1})))
    for first,second in(((0,0,1),(1,1,0)),((0,1,0),(1,0,1))):
        rule=strict_integer_response_classifier(q,4,(0,1,2),first,second)
        for d in(0,1):
            selected=second if rule['score_constant']+rule['score_weights'][0]*d<0 else first
            assert selected[1]==d and energy(q,[*selected,d])==0


def test_response_geometry_rejects_duplicate_axes_and_floating_coefficients():
    with pytest.raises(ValueError):affine_local_energy_difference([0]*7,3,[0,0],[0,0],[1,1])
    with pytest.raises(ValueError):affine_local_energy_difference([0.]*7,3,[0],[0],[1])

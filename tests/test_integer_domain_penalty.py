import itertools

import pytest


def test_gauge_aware_exact_line_polish_keeps_the_pullback_zero_set():
    from sat_qubo.integer_qubo_rechart import (
        integer_coordinate_pullback, exact_integer_coordinate_pullback,
        boolean_coordinate_gauge, _integer_cube_energies,
    )
    import numpy as np
    source=(1,2,2,1,-2,0,0,-2,0,-2,0)
    mask=(1,0,1,0)
    safe,_=integer_coordinate_pullback(source,1,((0,1),(3,-1)))
    exact,proof=exact_integer_coordinate_pullback(source,1,((0,1),(3,-1)),gauge_mask=mask)
    words=np.arange(16,dtype=np.uint64)
    bits=((words[:,None]>>np.arange(4,dtype=np.uint64))&1).astype(np.int64)
    baseline=_integer_cube_energies(boolean_coordinate_gauge(safe,mask),bits)
    energies=_integer_cube_energies(exact,bits)
    assert np.all(energies>=0)
    assert np.array_equal(energies==0,baseline==0)
    assert max(map(abs,exact))<=max(map(abs,boolean_coordinate_gauge(safe,mask)))
    assert proof['critical_witness_coordinates']=='before Boolean gauge'

from sat_qubo.integer_qubo_rechart import (
    _integer_coordinate_parts,exact_integer_coordinate_pullback,
    integer_coordinate_pullback,optimal_integer_domain_weight,
)
from sat_qubo.modular_qubo import qubo_energy

Q=(1,2,2,1,-2,0,0,-2,0,-2,0)


@pytest.mark.parametrize('signs,offset',[((1,-1),0),((1,1),-1),((-1,-1),1),((-1,1),0)])
def test_tight_penalty_has_exact_zero_preimage_and_least_nonnegative_domain_weight(signs,offset):
    addends=((0,signs[0]),(3,signs[1]))
    tightened,proof=exact_integer_coordinate_pullback(Q,1,addends,offset,chunk=3)
    bare,domain,_=_integer_coordinate_parts(Q,1,addends,offset)
    original,_=integer_coordinate_pullback(Q,1,addends,offset)
    assert proof['exact_cube_assignments']==16
    assert max(map(abs,tightened))<=max(map(abs,original))
    for bits in itertools.product((0,1),repeat=4):
        old=list(bits);old[1]=bits[1]-signs[0]*bits[0]-signs[1]*bits[3]-offset
        value=qubo_energy(tightened,bits)
        assert value>=0
        assert (value==0)==(old[1] in (0,1) and qubo_energy(Q,old)==0)
        if old[1] not in (0,1):assert value>=1
    minimum=proof['minimum_domain_penalty_weight']
    if minimum:
        word=proof['critical_weight_witness']['word']
        bits=tuple(word>>i&1 for i in range(4))
        assert qubo_energy(bare,bits)+(minimum-1)*qubo_energy(domain,bits)<=0


def test_source_correlation_can_make_the_safe_slope_penalty_unnecessary():
    _,proof=exact_integer_coordinate_pullback(Q,1,((0,1),(3,-1)))
    assert proof['minimum_domain_penalty_weight']==0
    assert proof['analytic_domain_penalty_weight']==2


@pytest.mark.parametrize('bare,domain,minimum',[
    ((5,-5,7),(2,-2,0),0),((9,-9,2),(-2,2,1),0),
    ((4,-4,3),(-2,2,0),2),((10,1,-7),(-3,2,1),1),
])
def test_one_line_lexicographic_optimizer_matches_bounded_exhaustive_oracle(bare,domain,minimum):
    result,weight,proof=optimal_integer_domain_weight(bare,domain,minimum)
    def score(q):return max(map(abs,q)),sum(x!=0 for x in q),sum(map(abs,q))
    candidates=[(score(tuple(a+k*b for a,b in zip(bare,domain))),k) for k in range(minimum,101)]
    assert (score(result),weight)==min(candidates)
    assert proof['coefficient_line_lex_optimal'] and not proof['globally_coefficient_optimal']


def test_exact_penalty_rejects_negative_inside_energy_and_unsafe_budgets():
    with pytest.raises(ValueError,match='negative energy'):
        exact_integer_coordinate_pullback(tuple(-x for x in Q),1,((0,1),(3,-1)))
    with pytest.raises(ValueError,match='budget'):
        exact_integer_coordinate_pullback(Q,1,((0,1),(3,-1)),maximum_width=30)
